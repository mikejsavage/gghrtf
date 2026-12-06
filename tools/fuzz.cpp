/* Fuzz: random source/listener poses, compare gghrtf vs OpenAL-soft loopback.
 *
 * Each test tears down and recreates the OpenAL device/context so the device-level
 * HRTF accumulator/history doesn't bleed between tests (an OpenAL-ism a per-source
 * library like gghrtf doesn't replicate). gghrtf uses a fresh per-source state for
 * each test, matching a fresh OpenAL device.
 *
 * Tests a random listener position + orientation and a sequence of source
 * positions (world space, 1 m away so OpenAL's distance gain is unity). Each
 * test renders several iterations with a moving source against a persistent ggh
 * state, so the HRIR crossfade (and other per-source state) is exercised.
 *
 * Deterministic (fixed seed). Reports the error distribution.
 *
 * Usage: fuzz [num-tests]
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
#include <numbers>
#include <random>
#include <vector>

static LPALCLOOPBACKOPENDEVICESOFT g_loop = nullptr;
static LPALCRENDERSAMPLESSOFT g_rend = nullptr;

static constexpr unsigned rate = 48000;
static constexpr unsigned frames = 2048;

static float dot( gghVec3 a, gghVec3 b ) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static gghVec3 operator-( gghVec3 a, gghVec3 b ) { return { a.x-b.x, a.y-b.y, a.z-b.z }; }
static gghVec3 operator*( gghVec3 v, float s ) { return { v.x*s, v.y*s, v.z*s }; }
static float len( gghVec3 v ) { return std::sqrt( dot( v, v ) ); }
static gghVec3 normalize( gghVec3 v ) { float const l = len( v ); return ( l > 0.0f ) ? v * ( 1.0f/l ) : v; }

/* OpenAL InverseClamped distance gain for Ref=1, Max=inf, Rolloff=1: 1/max(1,d).
 * (Max must be > Ref or OpenAL skips attenuation entirely.) */
static float distance_gain( float dist ) { return 1.0f / std::max( 1.0f, dist ); }

/* Uniform random unit vector. */
static gghVec3 random_unit( std::mt19937 & rng ) {
	std::uniform_real_distribution< float > cosEl( -1.0f, 1.0f );
	std::uniform_real_distribution< float > azDist( -std::numbers::pi_v< float >,
		std::numbers::pi_v< float > );
	float const el = std::asin( cosEl( rng ) );
	float const az = azDist( rng );
	return { std::cos( el ) * std::sin( az ), std::sin( el ), -std::cos( el ) * std::cos( az ) };
}

/* An up vector orthonormal to forward. */
static gghVec3 orthonormal_up( gghVec3 forward ) {
	gghVec3 const worldup = { 0.0f, 1.0f, 0.0f };
	gghVec3 up = normalize( worldup - forward * dot( worldup, forward ) );
	if( len( up ) < 0.5f ) {
		gghVec3 const alt = { 1.0f, 0.0f, 0.0f };
		up = normalize( alt - forward * dot( alt, forward ) );
	}
	return up;
}

struct Pose {
	gghVec3 listener_pos, forward, up;
};

/* Render a sequence of source positions (one per iteration) through both, with a
 * fresh OpenAL device/context so no HRTF state bleeds in from other tests. The
 * source keeps playing and the ggh state persists across iterations, so the
 * HRIR crossfade path is exercised. Returns the relative error (percent). */
static double RenderOne( Pose const & p, std::vector< gghVec3 > const & sources )
{
	auto *dev = g_loop( nullptr );
	ALCint a[] = { ALC_FREQUENCY, rate, ALC_FORMAT_CHANNELS_SOFT, ALC_STEREO_SOFT,
		ALC_FORMAT_TYPE_SOFT, ALC_FLOAT_SOFT, ALC_HRTF_SOFT, ALC_HRTF_ENABLED_SOFT,
		ALC_MONO_SOURCES, 4, 0 };
	auto *context = alcCreateContext( dev, a );
	alcMakeContextCurrent( context );

	alListener3f( AL_POSITION, p.listener_pos.x, p.listener_pos.y, p.listener_pos.z );
	ALfloat const orient[] = { p.forward.x, p.forward.y, p.forward.z, p.up.x, p.up.y, p.up.z };
	alListenerfv( AL_ORIENTATION, orient );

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
	alSourcei( src, AL_SOURCE_RELATIVE, AL_FALSE );
	alSourcei( src, AL_LOOPING, AL_TRUE );
	alSourcei( src, AL_BUFFER, buf );
	alSourcef( src, AL_REFERENCE_DISTANCE, 1.0f );
	alSourcef( src, AL_MAX_DISTANCE, 1e9f );   // > Ref so InverseClamped attenuates
	alSourcef( src, AL_ROLLOFF_FACTOR, 1.0f );
	alSourcePlay( src );

	gghListener const listener = { p.listener_pos, p.forward, p.up };
	gghSourceState state = {};

	double se = 0.0, ref = 0.0;
	std::vector< float > soft = std::vector< float >( frames * 2 );
	std::vector< float > mine = std::vector< float >( frames * 2 );
	for( gghVec3 const & source : sources ) {
		alSource3f( src, AL_POSITION, source.x, source.y, source.z );
		g_rend( dev, soft.data(), frames );

		float const g = distance_gain( len( source - listener.pos ) );
		for( unsigned off = 0; off < frames; off += 64 ) {
			unsigned const n = std::min( 64u, frames - off );
			ggh_binauralize( listener, &state, source, g, in.data() + off, n, mine.data() + off * 2 );
		}

		for( unsigned i = 0; i < frames * 2; i++ ) {
			double const diff = double( mine[ i ] ) - soft[ i ];
			se += diff * diff;
			ref += double( soft[ i ] ) * soft[ i ];
		}
	}

	alSourceStop( src );
	alDeleteBuffers( 1, &buf );
	alDeleteSources( 1, &src );
	alcMakeContextCurrent( nullptr );
	alcDestroyContext( context );
	alcCloseDevice( dev );

	return ( ref > 1e-9 ) ? 100.0 * std::sqrt( se / ref ) : 0.0;
}

int main( int argc, char **argv ) {
	unsigned const numTests = ( argc > 1 ) ? std::strtoul( argv[ 1 ], nullptr, 10 ) : 200;

	auto *d = alcOpenDevice( nullptr );
	g_loop = (LPALCLOOPBACKOPENDEVICESOFT)alcGetProcAddress( d, "alcLoopbackOpenDeviceSOFT" );
	g_rend = (LPALCRENDERSAMPLESSOFT)alcGetProcAddress( d, "alcRenderSamplesSOFT" );
	alcCloseDevice( d );
	if( !g_loop || !g_rend ) {
		std::fprintf( stderr, "missing loopback extensions\n" );
		return 1;
	}

	std::mt19937 rng( 12345 );
	std::uniform_real_distribution< float > box( -1.0f, 1.0f );

	/* Iterations per test: a moving source across several mixes, so the HRIR
	 * crossfade (and other per-source state) is exercised. */
	constexpr unsigned iters = 4;

	std::vector< float > errors;
	double worstErr = 0;
	Pose worst{};
	std::vector< gghVec3 > worstSources;
	for( unsigned t = 0; t < numTests; t++ ) {
		Pose p;
		p.listener_pos = { box( rng ), box( rng ), box( rng ) };
		p.forward = random_unit( rng );
		p.up = orthonormal_up( p.forward );

		/* A sequence of source positions at random distances (0.2–20 m) and
		 * directions, so the InverseClamped distance gain is exercised too. */
		std::uniform_real_distribution< float > distDist( 0.2f, 20.0f );
		std::vector< gghVec3 > sources;
		for( unsigned k = 0; k < iters; k++ )
			sources.push_back( p.listener_pos - random_unit( rng ) * distDist( rng ) );

		double const err = RenderOne( p, sources );
		errors.push_back( err );
		if( err > worstErr ) { worstErr = err; worst = p; worstSources = sources; }
	}

	std::sort( errors.begin(), errors.end() );
	std::printf( "n=%zu  min=%.2f%%  median=%.2f%%  p90=%.2f%%  p99=%.2f%%  max=%.2f%%\n",
		errors.size(), errors.front(), errors[ errors.size() / 2 ],
		errors[ errors.size() * 9 / 10 ], errors[ errors.size() * 99 / 100 ],
		errors.back() );
	std::printf( "worst: err=%.2f%%\n", worstErr );
	std::printf( "  listener_pos=(%f %f %f) forward=(%f %f %f) up=(%f %f %f)\n",
		double(worst.listener_pos.x), double(worst.listener_pos.y), double(worst.listener_pos.z),
		double(worst.forward.x), double(worst.forward.y), double(worst.forward.z),
		double(worst.up.x), double(worst.up.y), double(worst.up.z) );
	for( gghVec3 const & s : worstSources )
		std::printf( "  source_pos=(%f %f %f)\n", double( s.x ), double( s.y ), double( s.z ) );
	unsigned const buckets[] = { 1, 5, 10, 25, 50, 100, 1000 };
	for( unsigned b = 0; b < sizeof( buckets ) / sizeof( buckets[ 0 ] ); b++ ) {
		unsigned count = 0;
		for( double e : errors )
			if( e < buckets[ b ] ) count++;
		std::printf( "  < %4u%%: %u\n", buckets[ b ], count );
	}
	return 0;
}
