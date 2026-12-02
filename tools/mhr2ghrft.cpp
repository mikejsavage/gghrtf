/* mhr2ghrft: converts an OpenAL-soft .mhr (v3) HRTF data set into the GHRTF
 * format used by gghrtf. The output is a header + 16-aligned sections that are
 * a direct image of the gghContext arrays.
 *
 * Usage: mhr2ghrft input.mhr output.ghrft
 */

#include "gghrtf.h"
#include "ghrft_format.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <numbers>
#include <numeric>
#include <span>
#include <vector>

namespace {

constexpr size_t HeaderMarkerSize = 8;
constexpr unsigned MIN_IR_LENGTH = 8u;
constexpr unsigned HRIR_LENGTH = 128;
constexpr unsigned MAX_HRIR_DELAY = 63;

[[noreturn]] void PrematureEOF() {
	std::fprintf( stderr, "premature end of file\n" );
	std::exit( 1 );
}

uint32_t readle( std::span< std::uint8_t > &data, size_t bytes ) {
	if( data.size() < bytes )
		PrematureEOF();
	uint32_t v = 0;
	for( size_t i = 0; i < bytes; i++ )
		v |= uint32_t{ data[ i ] } << ( 8 * i );
	data = data.subspan( bytes );
	return v;
}

float read24( std::span< std::uint8_t > &data ) {
	if( data.size() < 3 )
		PrematureEOF();
	int32_t v = data[ 0 ] | ( data[ 1 ] << 8 ) | ( data[ 2 ] << 16 );
	if( v & 0x800000 )
		v |= ~0xffffff;
	data = data.subspan( 3 );
	return float( v ) / 8388608.0f;
}

size_t align16( size_t v ) { return ( v + 15 ) / 16 * 16; }

/* Polyphase sinc resampler, for rate-converting the HRIRs. Lifted from the
 * original OpenAL-soft HRTF path. */
struct Resampler {
	unsigned p{}, q{}, m{}, l{};
	std::vector< double > f;

	static double bessel_i0( double x ) {
		double const x2 = x / 2.0;
		double term = 1.0, sum = 1.0, last = 0.0;
		int k = 1;
		do { double const y = x2 / k; ++k; last = sum; term *= y * y; sum += term; } while( sum != last );
		return sum;
	}
	static double sinc( double x ) {
		if( std::abs( x ) < 1e-9 ) return 1.0;
		return std::sin( std::numbers::pi * x ) / ( std::numbers::pi * x );
	}
	static double kaiser( double beta, double k, double b0 ) {
		if( !( k >= -1.0 && k <= 1.0 ) ) return 0.0;
		return bessel_i0( beta * std::sqrt( 1.0 - k * k ) ) / b0;
	}
	static unsigned kaiser_order( double rejection, double transition ) {
		double const w_t = 2.0 * std::numbers::pi * transition;
		if( rejection > 21.0 ) return unsigned( std::ceil( ( rejection - 7.95 ) / ( 2.285 * w_t ) ) );
		return unsigned( std::ceil( 5.79 / w_t ) );
	}
	static double kaiser_beta( double rejection ) {
		if( rejection > 50.0 ) return 0.1102 * ( rejection - 8.7 );
		if( rejection >= 21.0 )
			return ( 0.5842 * std::pow( rejection - 21.0, 0.4 ) ) + ( 0.07886 * ( rejection - 21.0 ) );
		return 0.0;
	}
	static double sinc_filter( unsigned l, double beta, double b0, double gain, double cutoff, unsigned i ) {
		double const x = double( i ) - l;
		return kaiser( beta, x / l, b0 ) * 2.0 * gain * cutoff * sinc( 2.0 * cutoff * x );
	}

	void init( unsigned src_rate, unsigned dst_rate ) {
		unsigned const gcd = std::gcd( src_rate, dst_rate );
		p = dst_rate / gcd;
		q = src_rate / gcd;
		double cutoff, width;
		if( p > q ) { cutoff = 0.47 / p; width = 0.03 / p; }
		else        { cutoff = 0.47 / q; width = 0.03 / q; }
		unsigned const l_ = ( kaiser_order( 180.0, width ) + 1u ) / 2u;
		double const beta = kaiser_beta( 180.0 );
		double const b0 = bessel_i0( beta );
		m = l_ * 2u + 1u;
		l = l_;
		f.resize( m );
		for( unsigned i = 0; i < m; i++ )
			f[ i ] = sinc_filter( l, beta, b0, p, cutoff, i );
	}

	void process( std::span< const double > in, std::span< double > out ) const {
		if( out.empty() ) return;
		std::span< const double > const ff = std::span< const double >{ f };
		size_t const pp = p, qq = q, mm = m;
		size_t ll = l;
		for( size_t oi = 0; oi < out.size(); oi++ ) {
			size_t j_s = ll / pp;
			size_t j_f = ll % pp;
			ll += qq;
			if( j_f >= mm ) { out[ oi ] = 0.0; continue; }
			size_t filt_len = ( mm - j_f - 1 ) / pp + 1;
			if( j_s + 1 > in.size() ) {
				size_t const skip = std::min( j_s + 1 - in.size(), filt_len );
				j_f += pp * skip;
				j_s -= skip;
				filt_len -= skip;
			}
			if( filt_len == 0 || j_s + 1 > in.size() ) { out[ oi ] = 0.0; continue; }
			size_t const start = j_s + 1 - std::min( j_s + 1, filt_len );
			double acc = 0.0;
			for( size_t k = 0; k < std::min( j_s + 1, filt_len ); k++ ) {
				acc += ff[ j_f ] * in[ start + k ];
				j_f += pp;
			}
			out[ oi ] = acc;
		}
	}
};

/* Resamples taps + delays in place from src_rate to dst_rate (one channel). */
void resample( std::vector< float > &taps, size_t irTotal, size_t irSize,
	std::vector< std::uint8_t > &delays, unsigned src_rate, unsigned dst_rate ) {
	if( src_rate == dst_rate )
		return;
	Resampler rs = {};
	rs.init( src_rate, dst_rate );
	std::array< std::array< double, HRIR_LENGTH >, 2 > inout = {};
	for( size_t i = 0; i < irTotal; i++ ) {
		float *t = &taps[ i * irSize ];
        for( size_t j = 0; j < irSize; j++ ) inout[ 0 ][ j ] = t[ j ];
        rs.process( std::span{ inout[ 0 ] }.first( irSize ), std::span{ inout[ 1 ] }.first( irSize ) );
        for( size_t j = 0; j < irSize; j++ ) t[ j ] = float( inout[ 1 ][ j ] );
    }
    float const rate_scale = float( dst_rate ) / float( src_rate );
    for( auto &d : delays )
        d = std::uint8_t( std::round( d * rate_scale ) );
}

} /* namespace */

int main( int argc, char **argv ) {
	if( argc != 3 ) {
		std::fprintf( stderr, "usage: %s input.mhr output.ghrft\n", argv[ 0 ] );
		return 2;
	}

	std::ifstream file = std::ifstream{ argv[ 1 ], std::ios::binary };
	if( !file ) {
		std::perror( argv[ 1 ] );
		return 1;
	}
	std::vector< std::uint8_t > data = std::vector< std::uint8_t >{ std::istreambuf_iterator< char >{ file }, {} };
	std::span< std::uint8_t > view = std::span{ data };

	if( view.size() < HeaderMarkerSize
		|| std::memcmp( view.data(), "MinPHR03", HeaderMarkerSize ) != 0 ) {
		std::fprintf( stderr, "%s: not a v3 .mhr file\n", argv[ 1 ] );
		return 1;
	}
	view = view.subspan( HeaderMarkerSize );

	uint32_t const rate = readle( view, 4 );
	uint32_t const channelType = readle( view, 1 );
	uint32_t const irSize = readle( view, 1 );
	uint32_t const fdCount = readle( view, 1 );
	if( channelType > 1 || irSize < MIN_IR_LENGTH || irSize > HRIR_LENGTH || fdCount != 1 ) {
		std::fprintf( stderr, "%s: unsupported v3 header (need single field)\n", argv[ 1 ] );
		return 1;
	}

	/* Single field: read its distance (ignored) and elevation count. */
	(void)readle( view, 2 );
	uint32_t const ev_count = readle( view, 1 );
	std::vector< uint16_t > azimuths = std::vector< uint16_t >( ev_count );
	for( size_t i = 0; i < azimuths.size(); i++ )
		azimuths[ i ] = readle( view, 1 );

	size_t irTotal = 0;
	for( auto az : azimuths )
		irTotal += az;

	/* The file stores all taps first, then all delays. Only the left ear is
	 * kept; the right ear is reflected at load time. */
	std::vector< float > taps = std::vector< float >( irTotal * irSize );
	for( size_t i = 0; i < irTotal; i++ ) {
		for( size_t j = 0; j < irSize; j++ ) {
			taps[ i * irSize + j ] = read24( view );
			if( channelType == 1 )
				(void)read24( view ); /* right ear, discarded */
		}
	}
	std::vector< std::uint8_t > delays = std::vector< std::uint8_t >( irTotal );
	for( size_t i = 0; i < irTotal; i++ ) {
		delays[ i ] = readle( view, 1 );
		if( channelType == 1 )
			(void)readle( view, 1 ); /* right ear, discarded */
	}

	/* v3 is already farthest-first, which is what getCoeffs expects. */
	unsigned const outRate = ( argc > 3 ) ? std::strtoul( argv[ 3 ], nullptr, 10 ) : rate;
	resample( taps, irTotal, irSize, delays, rate, outRate );

	/* Quantize taps to 16-bit (they lie in [-1,1]). */
	std::vector< std::int16_t > taps16 = std::vector< std::int16_t >( taps.size() );
	for( size_t i = 0; i < taps.size(); i++ )
		taps16[ i ] = std::int16_t( std::lround( taps[ i ] * 32767.0 ) );

	/* Lay out the file: header, then each section 16-aligned. */
	size_t offset = align16( sizeof( gghHeader ) );
	size_t const elevsOff = offset;  offset = align16( offset + azimuths.size() * sizeof( uint16_t ) );
	size_t const tapsOff = offset;   offset = align16( offset + taps16.size() * sizeof(std::int16_t) );
	size_t const delaysOff = offset; offset = align16( offset + delays.size() * sizeof(std::uint8_t) );

	std::vector< std::uint8_t > out = std::vector< std::uint8_t >( offset );
	gghHeader *hdr = reinterpret_cast< gghHeader * >( out.data() );
	std::memcpy( hdr->magic, GGHRTF_MAGIC, sizeof( hdr->magic ) );
	hdr->sample_rate = outRate;
	hdr->taps_per_hrir = irSize;
	hdr->sections[ GGH_SECTION_ELEVS ]  = { std::uint32_t( elevsOff ),  std::uint32_t( azimuths.size() * sizeof( uint16_t ) ) };
	hdr->sections[ GGH_SECTION_TAPS ]   = { std::uint32_t( tapsOff ),   std::uint32_t( taps16.size() * sizeof(std::int16_t) ) };
	hdr->sections[ GGH_SECTION_DELAYS ] = { std::uint32_t( delaysOff ), std::uint32_t( delays.size() * sizeof(std::uint8_t) ) };

	std::memcpy( out.data() + elevsOff,  azimuths.data(), azimuths.size() * sizeof( uint16_t ) );
	std::memcpy( out.data() + tapsOff,   taps16.data(),   taps16.size() * sizeof(std::int16_t) );
	std::memcpy( out.data() + delaysOff, delays.data(),  delays.size() * sizeof(std::uint8_t) );

	std::ofstream of = std::ofstream{ argv[ 2 ], std::ios::binary };
	if( !of ) {
		std::perror( argv[ 2 ] );
		return 1;
	}
	of.write( reinterpret_cast< char * >( out.data() ), out.size() );
	std::printf( "wrote %s (%zu bytes, %zu IRs, irSize=%u, %uhz)\n", argv[ 2 ], out.size(), irTotal,
		unsigned( irSize ), unsigned( rate ) );
	return 0;
}
