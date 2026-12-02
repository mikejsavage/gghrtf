#include "gghrtf.h"
#include "ghrft_format.h"

#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

template< typename T, typename M, size_t N >
constexpr size_t array_size( const M( T::* )[ N ] ) { return N; }

static constexpr float PI = float( M_PI );
static constexpr float InvPI = float( 1.0 / M_PI );

struct gghDelays { uint8_t l, r; };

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
	size_t idx = size_t( coord );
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

static float blend( const gghContext & ctx, size_t ir_base, size_t az_count, size_t azimuth_offset, float weight, float * out ) {
	constexpr float DelayScale = 0.25f; // convert 6.2 fixed to float
	constexpr float Dequantize = 1.0f / 32767.0f; // s16 -> [-1-eps, 1]

	size_t idx = ir_base + azimuth_offset % az_count;
	const int16_t * hrir = &ctx.taps.ptr[ idx * ctx.taps_per_hrir ];
	for( size_t i = 0; i < ctx.taps_per_hrir; i++ ) {
		out[ i ] += hrir[ i ] * ( Dequantize * weight );
	}
	return ctx.delays.ptr[ idx ] * DelayScale * weight;
}

static gghDelays bilerp_hrir( const gghContext & ctx, float elevation, float azimuth, float ( &hrir_l )[ GGHRTF_MAX_HRIR_SIZE ], float ( &hrir_r )[ GGHRTF_MAX_HRIR_SIZE ] ) {
	gghIndexAndBlend elev0 = elevation_index( ctx.azimuths_per_elevation.n, elevation );
	size_t elev1 = min2( elev0.idx + 1, ctx.azimuths_per_elevation.n - 1 );

	size_t ir0 = 0;
	for( size_t i = 0; i < elev0.idx; i++ ) {
		ir0 += ctx.azimuths_per_elevation.ptr[ i ];
	}
	size_t ir1 = elev1 == elev0.idx ? ir0 : ir0 + ctx.azimuths_per_elevation.ptr[ elev0.idx ];

	size_t azcount0 = ctx.azimuths_per_elevation.ptr[ elev0.idx ];
	size_t azcount1 = ctx.azimuths_per_elevation.ptr[ elev1 ];

	gghIndexAndBlend az0L = azimuth_index( azcount0, azimuth );
	gghIndexAndBlend az1L = azimuth_index( azcount1, azimuth );
	gghIndexAndBlend az0R = { ( azcount0 - az0L.idx ) % azcount0, az0L.t }; // mirror left to right
	gghIndexAndBlend az1R = { ( azcount1 - az1L.idx ) % azcount1, az1L.t };

	for( size_t i = 0; i < GGHRTF_MAX_HRIR_SIZE; i++ ) {
		hrir_l[ i ] = 0.0f;
		hrir_r[ i ] = 0.0f;
	}

	float left_delay = 0.0f;
	left_delay += blend( ctx, ir0, azcount0, az0L.idx,     ( 1.0f - elev0.t ) * ( 1.0f - az0L.t ), hrir_l );
	left_delay += blend( ctx, ir0, azcount0, az0L.idx + 1, ( 1.0f - elev0.t ) * (        az0L.t ), hrir_l );
	left_delay += blend( ctx, ir1, azcount1, az1L.idx,     (        elev0.t ) * ( 1.0f - az1L.t ), hrir_l );
	left_delay += blend( ctx, ir1, azcount1, az1L.idx + 1, (        elev0.t ) * (        az1L.t ), hrir_l );

	float right_delay = 0.0f;
	right_delay += blend( ctx, ir0, azcount0, az0R.idx,                ( 1.0f - elev0.t ) * ( 1.0f - az0R.t ), hrir_r );
	right_delay += blend( ctx, ir0, azcount0, az0R.idx + azcount0 - 1, ( 1.0f - elev0.t ) * ( az0R.t ),        hrir_r );
	right_delay += blend( ctx, ir1, azcount1, az1R.idx,                (        elev0.t ) * ( 1.0f - az1R.t ), hrir_r );
	right_delay += blend( ctx, ir1, azcount1, az1R.idx + azcount1 - 1, (        elev0.t ) * ( az1R.t ),        hrir_r );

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
		.taps = decode_section< int16_t >( data, n, GGH_SECTION_TAPS ),
		.delays = decode_section< uint8_t >( data, n, GGH_SECTION_DELAYS ),
	};

	return ctx->azimuths_per_elevation.n > 0 && ctx->taps.n > 0 && ctx->delays.n > 0;
}

void ggh_set_listener( gghContext * ctx, gghVec3 pos, gghVec3 forward, gghVec3 up ) {
	ctx->listener.pos = pos;
	ctx->listener.forward = forward;
	ctx->listener.up = up;
}

static float convolve( const float * hrir, size_t taps, const float * history, size_t history_size, size_t read_pos ) {
	float out = 0.0f;
	for( size_t j = 0; j < taps; j++ ) {
		out += hrir[ j ] * history[ ( read_pos - j ) % history_size ];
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

	float hrir_l[ GGHRTF_MAX_HRIR_SIZE ];
	float hrir_r[ GGHRTF_MAX_HRIR_SIZE ];
	gghDelays delays = bilerp_hrir( *ctx, asinf( clamp11( y ) ), atan2f( x, -z ), hrir_l, hrir_r );
	size_t taps = ctx->taps_per_hrir;

	// Abruptly switching filters causes audible clicking, so blend the previous and current filters
	// over (up to) 64 samples
	size_t blend_samples = 0;
	if( state->has_prev ) {
		bool differs = state->prev_l.delay != delays.l || state->prev_r.delay != delays.r;
		differs = differs || memcmp( state->prev_l.hrir, hrir_l, ctx->taps_per_hrir * sizeof( float ) ) != 0;
		differs = differs || memcmp( state->prev_r.hrir, hrir_r, ctx->taps_per_hrir * sizeof( float ) ) != 0;
		blend_samples = differs ? min2( num_frames, size_t( 64 ) ) : 0;
	}

	size_t c = state->cursor;
	constexpr size_t history_size = array_size( &gghSourceState::history );
	for( size_t i = 0; i < num_frames; i++ ) {
		state->history[ c % history_size ] = in_mono[ i ];

		float l = convolve( hrir_l, taps, state->history, history_size, c - delays.l );
		float r = convolve( hrir_r, taps, state->history, history_size, c - delays.r );

		if( i < blend_samples ) {
			float t = float( i + 1 ) / float( blend_samples );
			l = lerp( convolve( state->prev_l.hrir, taps, state->history, history_size, c - state->prev_l.delay ), t, l );
			r = lerp( convolve( state->prev_r.hrir, taps, state->history, history_size, c - state->prev_r.delay ), t, r );
		}

		out_stereo[ i * 2 + 0 ] = l;
		out_stereo[ i * 2 + 1 ] = r;
		c = ( c + 1 ) % history_size;
	}
	state->cursor = c;

	state->has_prev = true;
	memcpy( state->prev_l.hrir, hrir_l, ctx->taps_per_hrir * sizeof( float ) );
	memcpy( state->prev_r.hrir, hrir_r, ctx->taps_per_hrir * sizeof( float ) );
	state->prev_l.delay = delays.l;
	state->prev_r.delay = delays.r;
}
