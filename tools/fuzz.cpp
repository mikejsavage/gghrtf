/* Fuzz: random source directions, compare gghrtf vs OpenAL-soft loopback.
 * Reports the error distribution to see if mismatches are a seam artifact
 * (only near certain angles) or systematic.
 *
 * Usage: fuzz <gghrtf-image.ghrft> [num-tests]
 */

#define AL_ALEXT_PROTOTYPES
#include "gghrtf2.h"
#include <AL/alc.h>
#include <AL/al.h>
#include <AL/alext.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <numbers>
#include <random>
#include <vector>

static LPALCLOOPBACKOPENDEVICESOFT loop = nullptr;
static LPALCRENDERSAMPLESSOFT rend = nullptr;

int main( int argc, char **argv ) {
	if( argc < 2 ) {
		std::fprintf( stderr, "usage: %s <gghrtf-image.ghrft> [num-tests]\n", argv[ 0 ] );
		return 2;
	}
	unsigned const numTests = ( argc > 2 ) ? std::strtoul( argv[ 2 ], nullptr, 10 ) : 200;

	auto *d = alcOpenDevice( nullptr );
	loop = (LPALCLOOPBACKOPENDEVICESOFT)alcGetProcAddress( d, "alcLoopbackOpenDeviceSOFT" );
	rend = (LPALCRENDERSAMPLESSOFT)alcGetProcAddress( d, "alcRenderSamplesSOFT" );
	alcCloseDevice( d );

	constexpr unsigned rate = 48000;
	constexpr unsigned frames = 2048;

	auto *dev = loop( nullptr );
	ALCint a[] = { ALC_FREQUENCY, rate, ALC_FORMAT_CHANNELS_SOFT, ALC_STEREO_SOFT,
		ALC_FORMAT_TYPE_SOFT, ALC_FLOAT_SOFT, ALC_HRTF_SOFT, ALC_HRTF_ENABLED_SOFT,
		ALC_MONO_SOURCES, 4, 0 };
	auto *context = alcCreateContext( dev, a );
	alcMakeContextCurrent( context );

	ALuint src = 0;
	alGenSources( 1, &src );
	alSourcei( src, AL_SOURCE_RELATIVE, AL_TRUE );
	alSourcei( src, AL_LOOPING, AL_FALSE );

	std::vector< float > in = std::vector< float >( frames );
	for( unsigned i = 0; i < frames; i++ ) {
		float const t = float( i ) / rate;
		in[ i ] = 0.5f * std::sin( 2.0f * std::numbers::pi_v< float > * 220.0f * t );
	}
	ALuint buf = 0;
	alGenBuffers( 1, &buf );
	alBufferData( buf, AL_FORMAT_MONO_FLOAT32, in.data(), frames * sizeof( float ), rate );
	alSourcei( src, AL_BUFFER, buf );

	std::ifstream img = std::ifstream{ argv[ 1 ], std::ios::binary | std::ios::ate };
	std::vector< std::uint8_t > image( static_cast< std::size_t >( img.tellg() ) );
	img.seekg( 0 );
	img.read( reinterpret_cast< char * >( image.data() ), image.size() );

	gghContext data2 = {};
	if( !ggh_init( &data2, image.data(), image.size() ) ) {
		std::fprintf( stderr, "ggh_init failed\n" );
		return 1;
	}

	std::mt19937 rng( 12345 );
	std::uniform_real_distribution< float > cosEl( -1.0f, 1.0f );
	std::uniform_real_distribution< float > azDist( -std::numbers::pi_v< float >,
		std::numbers::pi_v< float > );

	std::vector< float > errors;
	float worstEl = 0, worstAz = 0;
	double worstErr = 0;
	for( unsigned t = 0; t < numTests; t++ ) {
		/* Random direction (uniform on sphere). */
		float const el = std::asin( cosEl( rng ) );
		float const az = azDist( rng );
		gghVec3 const pos = { std::cos( el ) * std::sin( az ),
			std::sin( el ), -std::cos( el ) * std::cos( az ) };

		alSource3f( src, AL_POSITION, pos.x, pos.y, pos.z );
		std::vector< float > soft = std::vector< float >( frames * 2 );
		alSourcePlay( src );
		rend( dev, soft.data(), frames );
		alSourceStop( src );

		ggh_set_listener( &data2, { 0.0f, 0.0f, 0.0f }, { 0.0f, 0.0f, -1.0f },
			{ 0.0f, 1.0f, 0.0f } );
		gghSourceState state = {};
		std::vector< float > mine = std::vector< float >( frames * 2 );
		for( unsigned off = 0; off < frames; off += 64 ) {
			unsigned const n = std::min( 64u, frames - off );
			ggh_binauralize( &data2, &state, &pos, in.data() + off, mine.data() + off * 2, n );
		}

		double se = 0.0, ref = 0.0;
		for( unsigned i = 0; i < frames * 2; i++ ) {
			double const diff = double( mine[ i ] ) - soft[ i ];
			se += diff * diff;
			ref += double( soft[ i ] ) * soft[ i ];
		}
		if( ref > 1e-9 ) {
			double const err = 100.0 * std::sqrt( se / ref );
			errors.push_back( err );
			if( err > worstErr ) { worstErr = err; worstEl = el; worstAz = az; }
		}
	}

	std::sort( errors.begin(), errors.end() );
	std::printf( "n=%zu  min=%.2f%%  median=%.2f%%  p90=%.2f%%  p99=%.2f%%  max=%.2f%%\n",
		errors.size(), errors.front(), errors[ errors.size() / 2 ],
		errors[ errors.size() * 9 / 10 ], errors[ errors.size() * 99 / 100 ],
		errors.back() );
	std::printf( "worst: el=%f az=%f err=%.2f%%\n", double( worstEl ), double( worstAz ), worstErr );
	/* Histogram. */
	unsigned const buckets[] = { 1, 5, 10, 25, 50, 100, 1000 };
	for( unsigned b = 0; b < sizeof( buckets ) / sizeof( buckets[ 0 ] ); b++ ) {
		unsigned count = 0;
		for( double e : errors )
			if( e < buckets[ b ] ) count++;
		std::printf( "  < %4u%%: %u\n", buckets[ b ], count );
	}

	alDeleteBuffers( 1, &buf );
	alDeleteSources( 1, &src );
	alcMakeContextCurrent( nullptr );
	alcDestroyContext( context );
	alcCloseDevice( dev );
	return 0;
}