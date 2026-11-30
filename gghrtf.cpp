#include "gghrtf.h"
#include "ghrft_format.h"

#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static constexpr float DelayScale = 0.25f; // convert 6.2 fixed to float

template< typename T, size_t N >
static size_t array_size( const T ( &xs )[ N ] ) { return N; }

static constexpr float PI = float( M_PI );
static constexpr float InvPI = float( 1.0 / M_PI );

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

static float clamp11( float x ) {
	if( x < -1.0f ) return -1.0f;
	if( x > 1.0f ) return 1.0f;
	return x;
}

static float lerp( float a, float t, float b ) {
	return a * ( 1.0f - t ) + b * t;
}

struct gghIndexAndBlend {
	size_t idx;
	float t;
};

static gghIndexAndBlend indexify( float coord ) {
	size_t const idx = size_t( coord );
	return { idx, coord - float( idx ) };
}

static gghIndexAndBlend elevation_index( size_t n, float elevation ) {
	/* elevation in [-pi/2, pi/2] maps to [0, n-1]. */
	return indexify( ( elevation + PI / 2.0f ) * InvPI * float( n - 1 ) );
}

static gghIndexAndBlend azimuth_index( size_t n, float azimuth ) {
	/* azimuth in [-pi, pi] maps to [0.5n, 1.5n] and wraps around the circle. */
	gghIndexAndBlend b = indexify( ( InvPI * 0.5f * azimuth + 1.0f ) * float( n ) );
	b.idx %= n;
	return b;
}

static float blend( const gghContext & ctx, size_t ir_base, size_t az_count, size_t azimuth_offset, float weight, gghStereoSample ( &blended )[ GGHRTF_MAX_HRIR_SIZE ], float gghStereoSample::* ear ) {
	size_t const idx = ir_base + azimuth_offset % az_count;
	const float * hrir = &ctx.taps.ptr[ idx * ctx.taps_per_hrir ];
	for( size_t i = 0; i < ctx.taps_per_hrir; i++ )
		blended[ i ].*ear += hrir[ i ] * weight;
	return ctx.delays.ptr[ idx ] * DelayScale * weight;
}

static gghStereoDelay bilerp_hrir( const gghContext & ctx, float elevation, float azimuth, gghStereoSample ( &hrir )[ GGHRTF_MAX_HRIR_SIZE ] ) {
	gghIndexAndBlend elev0 = elevation_index( ctx.azimuths_per_elevation.n, elevation );
	size_t elev1 = min2( elev0.idx + 1, ctx.azimuths_per_elevation.n - 1 );

	size_t ir0 = 0;
	for( size_t i = 0; i < elev0.idx; i++ ) {
		ir0 += ctx.azimuths_per_elevation.ptr[ i ];
	}
	size_t ir1 = elev1 == elev0.idx ? ir0 : ir0 + ctx.azimuths_per_elevation.ptr[ elev0.idx ];

	size_t const azcount0 = ctx.azimuths_per_elevation.ptr[ elev0.idx ];
	size_t const azcount1 = ctx.azimuths_per_elevation.ptr[ elev1 ];

	gghIndexAndBlend az0L = azimuth_index( azcount0, azimuth );
	gghIndexAndBlend az1L = azimuth_index( azcount1, azimuth );
	gghIndexAndBlend az0R = { ( azcount0 - az0L.idx ) % azcount0, az0L.t }; // mirror left to right
	gghIndexAndBlend az1R = { ( azcount1 - az1L.idx ) % azcount1, az1L.t };

	for( size_t i = 0; i < GGHRTF_MAX_HRIR_SIZE; i++ ) {
		hrir[ i ] = { 0.0f, 0.0f };
	}

	float left_delay = 0.0f;
	left_delay += blend( ctx, ir0, azcount0, az0L.idx,     ( 1.0f - elev0.t ) * ( 1.0f - az0L.t ), hrir, &gghStereoSample::l );
	left_delay += blend( ctx, ir0, azcount0, az0L.idx + 1, ( 1.0f - elev0.t ) * (        az0L.t ), hrir, &gghStereoSample::l );
	left_delay += blend( ctx, ir1, azcount1, az1L.idx,     (        elev0.t ) * ( 1.0f - az1L.t ), hrir, &gghStereoSample::l );
	left_delay += blend( ctx, ir1, azcount1, az1L.idx + 1, (        elev0.t ) * (        az1L.t ), hrir, &gghStereoSample::l );

	float right_delay = 0.0f;
	right_delay += blend( ctx, ir0, azcount0, az0R.idx,                ( 1.0f - elev0.t ) * ( 1.0f - az0R.t ), hrir, &gghStereoSample::r );
	right_delay += blend( ctx, ir0, azcount0, az0R.idx + azcount0 - 1, ( 1.0f - elev0.t ) * ( az0R.t ),        hrir, &gghStereoSample::r );
	right_delay += blend( ctx, ir1, azcount1, az1R.idx,                (        elev0.t ) * ( 1.0f - az1R.t ), hrir, &gghStereoSample::r );
	right_delay += blend( ctx, ir1, azcount1, az1R.idx + azcount1 - 1, (        elev0.t ) * ( az1R.t ),        hrir, &gghStereoSample::r );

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
	if( memcmp( header->magic, GGHRTF_MAGIC, sizeof( header->magic ) ) != 0 )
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

static gghStereoSample convolve( const gghStereoSample * hrir, size_t taps, const float * history, size_t history_size, size_t lb, size_t rb ) {
	gghStereoSample out = { 0.0f, 0.0f };
	for( size_t j = 0; j < taps; j++ ) {
		out.l += hrir[ j ].l * history[ ( lb - j ) % history_size ];
		out.r += hrir[ j ].r * history[ ( rb - j ) % history_size ];
	}
	return out;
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

	gghStereoSample hrir[ GGHRTF_MAX_HRIR_SIZE ];
	gghStereoDelay delays = bilerp_hrir( *ctx, asinf( clamp11( y ) ), atan2f( x, -z ), hrir );
	size_t taps = ctx->taps_per_hrir;

	// Abruptly switching filters causes audible clicking, so blend the previous and current filters
	// over (up to) 64 samples
	size_t fademix = 0;
	if( state->has_prev && ( state->prev_delay_l != delays.l || state->prev_delay_r != delays.r || memcmp( state->prev_hrir, hrir, sizeof( hrir ) ) != 0 ) ) {
		fademix = min2( num_frames, size_t( 64 ) );
	}

	size_t w = state->cursor;
	size_t history_size = array_size( state->history );
	for( size_t i = 0; i < num_frames; i++ ) {
		state->history[ w % history_size ] = in_mono[ i ];

		gghStereoSample n = convolve( hrir, taps, state->history, history_size, w - delays.l, w - delays.r );
		if( i < fademix ) {
			gghStereoSample o = convolve( state->prev_hrir, taps, state->history, history_size, w - state->prev_delay_l, w - state->prev_delay_r );
			float t = float( i + 1 ) / float( fademix );
			n.l = lerp( o.l, t, n.l );
			n.r = lerp( o.r, t, n.r );
		}

		out_stereo[ i * 2 + 0 ] = n.l;
		out_stereo[ i * 2 + 1 ] = n.r;
		w = ( w + 1 ) % history_size;
	}
	state->cursor = w;

	state->has_prev = true;
	memcpy( state->prev_hrir, hrir, sizeof( hrir ) );
	state->prev_delay_l = delays.l;
	state->prev_delay_r = delays.r;
}
