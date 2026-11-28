#include "gghrtf.h"
#include "ghrft_format.h"

#include <algorithm>
#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static constexpr size_t MaxHRIRSize = 128;
static constexpr size_t HRIR_HISTORY = 64;
static constexpr float DelayScale = 0.25f; // convert 6.2 fixed to float

static constexpr float PI = float( M_PI );
static constexpr float InvPI = float( 1.0 / M_PI );

struct gghStereoSample { float l, r; };
struct gghStereoDelay { uint8_t l, r; };

static gghVec3 operator-( gghVec3 lhs, gghVec3 rhs ) {
	return { lhs.x - rhs.x, lhs.y - rhs.y, lhs.z - rhs.z };
}

static gghVec3 operator/( gghVec3 v, float d ) {
	float scale = 1.0f / d;
	return { v.x * scale, v.y * scale, v.z * scale };
}

static float dot( gghVec3 lhs, gghVec3 rhs ) {
	return lhs.x * rhs.x + lhs.y * rhs.y + lhs.z * rhs.z;
}

static gghVec3 cross( gghVec3 lhs, gghVec3 rhs ) {
	return {
		lhs.y * rhs.z - lhs.z * rhs.y,
		lhs.z * rhs.x - lhs.x * rhs.z,
		lhs.x * rhs.y - lhs.y * rhs.x,
	};
}

static float length( gghVec3 v ) {
	return sqrtf( dot( v, v ) );
}

static gghVec3 normalize_or_0( gghVec3 v ) {
	float len = length( v );
	return len == 0.0f ? v : v / len;
}

template< typename T >
T min2( T a, T b ) {
	return a < b ? a : b;
}

struct gghIndexAndBlend {
	size_t idx;
	float t;
};

static gghIndexAndBlend index_and_blend( size_t n, float t01 ) {
	// t in [0, 1]
	float scaled = t01 * float( n - 1 );
	size_t idx = size_t( scaled );
	return { idx, scaled - idx };
}

static gghIndexAndBlend find_elevation( size_t n, float elevation ) {
	// elevation in [-pi/2, pi/2]
	return index_and_blend( n, ( elevation + InvPI / 2.0f ) / InvPI );
}

static gghIndexAndBlend find_azimuth( size_t n, float azimuth ) {
	// azimuth in [-pi, pi]
	return index_and_blend( n, ( azimuth + PI ) / ( PI * 2.0f ) );
}

static float blend_l( const gghContext & ctx, size_t elevation_base, size_t elevation_idx, size_t azimuth_offset, float weight, gghStereoSample ( &blended )[ MaxHRIRSize ] ) {
	size_t idx = elevation_base + azimuth_offset % ctx.azimuths_per_elevation.ptr[ elevation_idx ];
	const float * hrir = &ctx.taps.ptr[ idx * ctx.taps_per_hrir ];
	for( size_t i = 0; i < ctx.taps_per_hrir; i++ ) {
		blended[ i ].l += hrir[ i ] * weight;
	}
	return ctx.delays.ptr[ idx ] * DelayScale;
}

static float blend_r( const gghContext & ctx, size_t elevation_base, size_t elevation_idx, size_t azimuth_offset, float weight, gghStereoSample ( &blended )[ MaxHRIRSize ] ) {
	size_t idx = elevation_base + azimuth_offset % ctx.azimuths_per_elevation.ptr[ elevation_idx ];
	const float * hrir = &ctx.taps.ptr[ idx * ctx.taps_per_hrir ];
	for( size_t i = 0; i < ctx.taps_per_hrir; i++ ) {
		blended[ i ].r += hrir[ i ] * weight;
	}
	return ctx.delays.ptr[ idx ] * DelayScale;
}

static gghStereoDelay bilerp_hrir( const gghContext & ctx, float elevation, float azimuth, gghStereoSample ( &hrir )[ MaxHRIRSize ] ) {
	gghIndexAndBlend elev0 = find_elevation( ctx.azimuths_per_elevation.n, elevation );
	size_t elev1 = min2( elev0.idx + 1, ctx.azimuths_per_elevation.n - 1 );

	size_t ir0 = 0;
	for( size_t i = 0; i < elev0.idx; i++ ) {
		ir0 += ctx.azimuths_per_elevation.ptr[ i ];
	}
	size_t ir1 = elev1 == elev0.idx ? ir0 : ir0 + ctx.azimuths_per_elevation.ptr[ elev0.idx ];

	gghIndexAndBlend az0L = find_azimuth( ctx.azimuths_per_elevation.ptr[ elev0.idx ], azimuth );
	gghIndexAndBlend az1L = find_azimuth( ctx.azimuths_per_elevation.ptr[ elev1 ], azimuth );
	gghIndexAndBlend az0R = find_azimuth( ctx.azimuths_per_elevation.ptr[ elev0.idx ], -azimuth );
	gghIndexAndBlend az1R = find_azimuth( ctx.azimuths_per_elevation.ptr[ elev1 ], -azimuth );

	for( size_t i = 0; i < ctx.taps_per_hrir; i++ ) {
		hrir[ i ] = { 0.0f, 0.0f };
	}

	float left_delay = 0.0f;
	left_delay += blend_l( ctx, elev0.idx, ir0, az0L.idx,     ( 1.0f - elev0.t ) * ( 1.0f - az0L.t ), hrir );
	left_delay += blend_l( ctx, elev0.idx, ir0, az0L.idx + 1, ( 1.0f - elev0.t ) * (        az0L.t ), hrir );
	left_delay += blend_l( ctx, elev1,     ir1, az1L.idx,     (        elev0.t ) * ( 1.0f - az1L.t ), hrir );
	left_delay += blend_l( ctx, elev1,     ir1, az1L.idx + 1, (        elev0.t ) * (        az1L.t ), hrir );

	float right_delay = 0.0f;
	right_delay += blend_r( ctx, elev0.idx, ir0, az0R.idx,     ( 1.0f - elev0.t ) * ( 1.0f - az0R.t ), hrir );
	right_delay += blend_r( ctx, elev0.idx, ir0, az0R.idx + 1, ( 1.0f - elev0.t ) * (        az0R.t ), hrir );
	right_delay += blend_r( ctx, elev1,     ir1, az1R.idx,     (        elev0.t ) * ( 1.0f - az1R.t ), hrir );
	right_delay += blend_r( ctx, elev1,     ir1, az1R.idx + 1, (        elev0.t ) * (        az1R.t ), hrir );

	return { uint8_t( roundf( left_delay ) ), uint8_t( roundf( right_delay ) ) };
}

template< typename T >
gghSpan< const T > decode_section( const void * data, size_t n, int type ) {
	const gghHeader * header = ( const gghHeader * ) data;
	gghSection section = header->sections[ type ];
	if( section.offset + section.size > n )
		return { };
	if( section.size % sizeof( T ) != 0 )
		return { };

	return { ( const T * )( ( const char * )( data ) + section.offset ), section.size / sizeof( T ) };
}

bool ggh_init( gghContext * ctx, const void * data, size_t n ) {
	if( n < sizeof( gghHeader ) )
		return false;
	const gghHeader * header = ( const gghHeader * ) data;
	if( memcmp( header->magic, "GGHRTFv1", sizeof( header->magic ) ) != 0 )
		return false;

	*ctx = gghContext {
		.sample_rate = header->sample_rate,
		.taps_per_hrir = uint8_t( header->taps_per_hrir ), // TODO: fix format
		.azimuths_per_elevation = decode_section< uint16_t >( data, n, GGH_SECTION_ELEVS ),
		.taps = decode_section< float >( data, n, GGH_SECTION_TAPS ), // TODO: maybe these can be quantized?
		.delays = decode_section< uint8_t >( data, n, GGH_SECTION_DELAYS ),
	};

	return ctx->azimuths_per_elevation.n > 0 && ctx->taps.n > 0 && ctx->delays.n > 0;
}

void ggh_set_listener( gghContext * ctx, gghVec3 pos, gghVec3 forward, gghVec3 up ) {
	ctx->listener.pos = pos;
	ctx->listener.forward = forward;
	ctx->listener.up = up;
}

void ggh_binauralize(
	const gghContext * ctx, gghSourceState * state, gghVec3 source_pos,
	const float * in_mono, float * out_stereo, size_t num_frames
) {
	if( num_frames == 0 )
		return;

	gghVec3 to_source = normalize_or_0( source_pos - ctx->listener.pos );
	gghVec3 right = cross( ctx->listener.forward, ctx->listener.up );
	float x =  dot( to_source, right );
	float y =  dot( to_source, ctx->listener.up );
	float z = -dot( to_source, ctx->listener.forward );

	gghStereoSample hrir[ MaxHRIRSize ];
	gghStereoDelay delays = bilerp_hrir( *ctx, asinf( std::clamp( y, -1.0f, 1.0f ) ), atan2f( x, -z ), hrir );

	size_t w = state->cursor;
	size_t maxChunk = MaxHRIRSize - ctx->taps_per_hrir;
	for( size_t base = 0; base < num_frames; base += maxChunk ) {
		size_t chunk = min2( num_frames - base, maxChunk );

		for( size_t i = 0; i < chunk; i++ ) {
			/* Write the current sample, then read the delayed sample (which
			 * is behind the write, so not yet overwritten this pass). */
			state->history[ ( w + i ) % HRIR_HISTORY ] = in_mono[ base + i ];
			size_t const src = ( w + i + HRIR_HISTORY - delays.l ) % HRIR_HISTORY;
			float const left = state->history[ src ];
			size_t const srcR = ( w + i + HRIR_HISTORY - delays.r ) % HRIR_HISTORY;
			float const right = state->history[ srcR ];
			for( unsigned j = 0; j < ctx->taps_per_hrir; j++ ) {
				state->accum[ ( i + j ) * 2 + 0 ] += hrir[ j ].l * left;
				state->accum[ ( i + j ) * 2 + 1 ] += hrir[ j ].r * right;
			}
		}
		for( size_t i = 0; i < chunk; i++ ) {
			out_stereo[ ( base + i ) * 2 + 0 ] = state->accum[ i * 2 + 0 ];
			out_stereo[ ( base + i ) * 2 + 1 ] = state->accum[ i * 2 + 1 ];
		}
		/* Shift the in-progress accumulation (accum[chunk..128]) to the front,
		 * clear the tail. */
		size_t tail = MaxHRIRSize - chunk;
		for( size_t i = 0; i < tail; i++ ) {
			state->accum[ i * 2 + 0 ] = state->accum[ ( chunk + i ) * 2 + 0 ];
			state->accum[ i * 2 + 1 ] = state->accum[ ( chunk + i ) * 2 + 1 ];
		}
		for( size_t i = 0; i < chunk; i++ ) {
			state->accum[ ( tail + i ) * 2 + 0 ] = 0.0f;
			state->accum[ ( tail + i ) * 2 + 1 ] = 0.0f;
		}
		w += chunk;
	}
	state->cursor = w;
}
