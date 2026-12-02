/* Fuzz: random source directions, compare gghrtf vs OpenAL-soft loopback.
 *
 * Each direction tears down and recreates the OpenAL device/context so the
 * device-level HRTF accumulator/history doesn't bleed between directions (an
 * OpenAL-ism a per-source library like gghrtf doesn't replicate). gghrtf uses a
 * fresh per-source state for each direction, matching a fresh OpenAL device.
 *
 * Deterministic (fixed seed). Reports the error distribution.
 *
 * Usage: fuzz <gghrtf-image.ghrft> [num-tests]
 */

#define AL_ALEXT_PROTOTYPES
#include "gghrtf.h"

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

static LPALCLOOPBACKOPENDEVICESOFT g_loop = nullptr;
static LPALCRENDERSAMPLESSOFT g_rend = nullptr;

static constexpr unsigned rate = 48000;
static constexpr unsigned frames = 2048;

/* Render one direction through both, with a fresh OpenAL device/context so no
 * HRTF state bleeds in. Returns the relative error (percent). */
static double RenderOne( gghContext * data, gghVec3 pos )
{
	auto *dev = g_loop( nullptr );
	ALCint a[] = { ALC_FREQUENCY, rate, ALC_FORMAT_CHANNELS_SOFT, ALC_STEREO_SOFT,
		ALC_FORMAT_TYPE_SOFT, ALC_FLOAT_SOFT, ALC_HRTF_SOFT, ALC_HRTF_ENABLED_SOFT,
		ALC_MONO_SOURCES, 4, 0 };
	auto *context = alcCreateContext( dev, a );
	alcMakeContextCurrent( context );

	std::vector< float > in = std::vector< float >( frames );
	for( unsigned i = 0; i < frames; i++ ) {
		float const t = float( i ) / rate;
		in[ i ] = 0.5f * std::sin( 2.0f * std::numbers::pi_v< float > * 220.0f * t );
	}
	ALuint buf = 0;
	alGenBuffers( 1, &buf );
	alBufferData( buf, AL_FORMAT_MONO_FLOAT32, in.data(), frames * sizeof( float ), rate );

	ALuint src = 0;
	alGenSources( 1, &src );
	alSourcei( src, AL_SOURCE_RELATIVE, AL_TRUE );
	alSourcei( src, AL_LOOPING, AL_FALSE );
	alSourcei( src, AL_BUFFER, buf );
	alSource3f( src, AL_POSITION, pos.x, pos.y, pos.z );

	std::vector< float > soft = std::vector< float >( frames * 2 );
	alSourcePlay( src );
	g_rend( dev, soft.data(), frames );
	alSourceStop( src );

	gghSourceState state = {};
	std::vector< float > mine = std::vector< float >( frames * 2 );
	for( unsigned off = 0; off < frames; off += 64 ) {
		unsigned const n = std::min( 64u, frames - off );
		ggh_binauralize( data, &state, pos, in.data() + off, mine.data() + off * 2, n );
	}

	double se = 0.0, ref = 0.0;
	for( unsigned i = 0; i < frames * 2; i++ ) {
		double const diff = double( mine[ i ] ) - soft[ i ];
		se += diff * diff;
		ref += double( soft[ i ] ) * soft[ i ];
	}

	alDeleteBuffers( 1, &buf );
	alDeleteSources( 1, &src );
	alcMakeContextCurrent( nullptr );
	alcDestroyContext( context );
	alcCloseDevice( dev );

	return ( ref > 1e-9 ) ? 100.0 * std::sqrt( se / ref ) : 0.0;
}

int main( int argc, char **argv ) {
	if( argc < 2 ) {
		std::fprintf( stderr, "usage: %s <gghrtf-image.ghrft> [num-tests]\n", argv[ 0 ] );
		return 2;
	}
	unsigned const numTests = ( argc > 2 ) ? std::strtoul( argv[ 2 ], nullptr, 10 ) : 200;

	auto *d = alcOpenDevice( nullptr );
	g_loop = (LPALCLOOPBACKOPENDEVICESOFT)alcGetProcAddress( d, "alcLoopbackOpenDeviceSOFT" );
	g_rend = (LPALCRENDERSAMPLESSOFT)alcGetProcAddress( d, "alcRenderSamplesSOFT" );
	alcCloseDevice( d );
	if( !g_loop || !g_rend ) {
		std::fprintf( stderr, "missing loopback extensions\n" );
		return 1;
	}

	std::ifstream img = std::ifstream{ argv[ 1 ], std::ios::binary | std::ios::ate };
	std::vector< std::uint8_t > image( static_cast< std::size_t >( img.tellg() ) );
	img.seekg( 0 );
	img.read( reinterpret_cast< char * >( image.data() ), image.size() );

	gghContext data = {};
	if( !ggh_init( &data, image.data(), image.size() ) ) {
		std::fprintf( stderr, "ggh_init failed\n" );
		return 1;
	}
	ggh_set_listener( &data, { 0.0f, 0.0f, 0.0f }, { 0.0f, 0.0f, -1.0f },
		{ 0.0f, 1.0f, 0.0f } );

	std::mt19937 rng( 12345 );
	std::uniform_real_distribution< float > cosEl( -1.0f, 1.0f );
	std::uniform_real_distribution< float > azDist( -std::numbers::pi_v< float >,
		std::numbers::pi_v< float > );

	std::vector< float > errors;
	float worstEl = 0, worstAz = 0;
	double worstErr = 0;
	for( unsigned t = 0; t < numTests; t++ ) {
		float const el = std::asin( cosEl( rng ) );
		float const az = azDist( rng );
		gghVec3 const pos = { std::cos( el ) * std::sin( az ),
			std::sin( el ), -std::cos( el ) * std::cos( az ) };

		double const err = RenderOne( &data, pos );
		errors.push_back( err );
		if( err > worstErr ) { worstErr = err; worstEl = el; worstAz = az; }
	}

	std::sort( errors.begin(), errors.end() );
	std::printf( "n=%zu  min=%.2f%%  median=%.2f%%  p90=%.2f%%  p99=%.2f%%  max=%.2f%%\n",
		errors.size(), errors.front(), errors[ errors.size() / 2 ],
		errors[ errors.size() * 9 / 10 ], errors[ errors.size() * 99 / 100 ],
		errors.back() );
	std::printf( "worst: el=%f az=%f err=%.2f%%\n", double( worstEl ), double( worstAz ), worstErr );
	unsigned const buckets[] = { 1, 5, 10, 25, 50, 100, 1000 };
	for( unsigned b = 0; b < sizeof( buckets ) / sizeof( buckets[ 0 ] ); b++ ) {
		unsigned count = 0;
		for( double e : errors )
			if( e < buckets[ b ] ) count++;
		std::printf( "  < %4u%%: %u\n", buckets[ b ], count );
	}
	return 0;
}