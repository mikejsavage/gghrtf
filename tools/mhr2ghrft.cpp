/* mhr2ghrft: converts an OpenAL-soft .mhr (v3) HRTF data set into a C header
 * of static const arrays for gghrtf, printed to stdout. The optional second
 * argument is the target sample rate (defaults to 44100).
 *
 * Usage: mhr2ghrft input.mhr [target-rate] > gghrtf_data.h
 */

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
	if( argc < 2 ) {
		std::fprintf( stderr, "usage: %s input.mhr [target-rate]\n", argv[ 0 ] );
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
	unsigned const outRate = ( argc > 2 ) ? std::strtoul( argv[ 2 ], nullptr, 10 ) : 44100;
	resample( taps, irTotal, irSize, delays, rate, outRate );

	/* Quantize taps to 16-bit (they lie in [-1,1]). */
	std::vector< std::int16_t > taps16 = std::vector< std::int16_t >( taps.size() );
	for( size_t i = 0; i < taps.size(); i++ )
		taps16[ i ] = std::int16_t( std::lround( taps[ i ] * 32767.0 ) );

	/* Emit the generated C header to stdout. */
	std::printf( "// generated by mhr2ghrft -- do not edit\n" );
	std::printf( "#pragma once\n" );
	std::printf( "#include <stdint.h>\n" );
	std::printf( "#include \"gghrtf.h\"\n\n" );
	std::printf( "template< typename T, typename M, size_t N > constexpr size_t array_size( const M ( T::* )[ N ] ) { return N; }\n" );
	std::printf( "struct gghHRIR16 { int16_t taps[ array_size( &gghHRIR::taps ) ]; uint8_t delay; };\n" );
	std::printf( "static constexpr uint32_t sample_rate = %u;\n\n", outRate );

	std::printf( "static constexpr struct { uint16_t azimuths; uint16_t base_hrir; } elevations[] = {\n" );
	size_t base = 0;
	for( size_t i = 0; i < azimuths.size(); i++ ) {
		std::printf( "\t{ %u, %zu },\n", azimuths[ i ], base );
		base += azimuths[ i ];
	}
	std::printf( "};\n\n" );

	/* Rotate each elevation's HRIRs by half its azimuth count, so the runtime
	 * azimuth_index can use the simpler [0,1] mapping (azimuth 0 -> index 0).
	 * new[i] = old[(i + n/2) % n]. */
	std::vector< size_t > perm( irTotal );
	{
		size_t b = 0;
		for( size_t e = 0; e < azimuths.size(); e++ ) {
			size_t const n = azimuths[ e ];
			for( size_t i = 0; i < n; i++ )
				perm[ b + i ] = b + ( i + n / 2 ) % n;
			b += n;
		}
	}

	std::printf( "static constexpr gghHRIR16 hrirs[] = {\n" );
	for( size_t i = 0; i < irTotal; i++ ) {
		size_t const s = perm[ i ];
		std::printf( "  { { " );
		for( size_t j = 0; j < irSize; j++ )
			std::printf( "%d%s ", taps16[ s * irSize + j ], ( j + 1 < irSize ? "," : "" ) );
		std::printf( "}, %u },\n", unsigned( delays[ s ] ) );
	}
	std::printf( "};\n" );

	std::fprintf( stderr, "wrote %zu IRs, irSize=%u, %uhz\n", irTotal, unsigned( irSize ), outRate );
	return 0;
}
