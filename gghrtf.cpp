#include "gghrtf.h"
#include "gghrtf_data.h"

#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static constexpr float PI = float( M_PI );
static constexpr float InvPI = float( 1.0 / M_PI );

template< typename T, size_t N >
constexpr size_t array_size( const T ( & )[ N ] ) { return N; }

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

static struct {
	gghVec3 pos;
	gghVec3 forward, up;
} listener;

void ggh_set_listener( gghVec3 pos, gghVec3 forward, gghVec3 up ) {
	listener = { pos, forward, up };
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

static bool operator!=( const gghHRIR & a, const gghHRIR & b ) {
	return a.delay == b.delay && memcmp( a.taps, b.taps, sizeof( a.taps ) ) == 0;
}

static float blend( size_t ir_base, size_t az_count, size_t azimuth_offset, float weight, gghHRIR * out ) {
	constexpr float DelayScale = 0.25f; // convert 6.2 fixed to float
	constexpr float Dequantize = 1.0f / 32767.0f; // s16 -> [-1-eps, 1]

	size_t idx = ir_base + azimuth_offset % az_count;
	gghHRIR16 const * src = &hrirs[ idx ];
	for( size_t i = 0; i < array_size( out->taps ); i++ ) {
		out->taps[ i ] += src->taps[ i ] * ( Dequantize * weight );
	}
	return src->delay * DelayScale * weight;
}

static void bilerp_hrir( float elevation, float azimuth, gghHRIR * l, gghHRIR * r ) {
	gghIndexAndBlend elev0 = elevation_index( array_size( azimuths_per_elevation ), elevation );
	size_t elev1 = min2( elev0.idx + 1, array_size( azimuths_per_elevation ) - 1 );

	size_t ir0 = 0;
	for( size_t i = 0; i < elev0.idx; i++ ) {
		ir0 += azimuths_per_elevation[ i ];
	}
	size_t ir1 = elev1 == elev0.idx ? ir0 : ir0 + azimuths_per_elevation[ elev0.idx ];

	size_t azcount0 = azimuths_per_elevation[ elev0.idx ];
	size_t azcount1 = azimuths_per_elevation[ elev1 ];

	gghIndexAndBlend az0L = azimuth_index( azcount0, azimuth );
	gghIndexAndBlend az1L = azimuth_index( azcount1, azimuth );
	gghIndexAndBlend az0R = { ( azcount0 - az0L.idx ) % azcount0, az0L.t }; // mirror left to right
	gghIndexAndBlend az1R = { ( azcount1 - az1L.idx ) % azcount1, az1L.t };

	*l = { };
	*r = { };

	float left_delay = 0.0f;
	left_delay += blend( ir0, azcount0, az0L.idx,     ( 1.0f - elev0.t ) * ( 1.0f - az0L.t ), l );
	left_delay += blend( ir0, azcount0, az0L.idx + 1, ( 1.0f - elev0.t ) * (        az0L.t ), l );
	left_delay += blend( ir1, azcount1, az1L.idx,     (        elev0.t ) * ( 1.0f - az1L.t ), l );
	left_delay += blend( ir1, azcount1, az1L.idx + 1, (        elev0.t ) * (        az1L.t ), l );

	float right_delay = 0.0f;
	right_delay += blend( ir0, azcount0, az0R.idx,                ( 1.0f - elev0.t ) * ( 1.0f - az0R.t ), r );
	right_delay += blend( ir0, azcount0, az0R.idx + azcount0 - 1, ( 1.0f - elev0.t ) * ( az0R.t ),        r );
	right_delay += blend( ir1, azcount1, az1R.idx,                (        elev0.t ) * ( 1.0f - az1R.t ), r );
	right_delay += blend( ir1, azcount1, az1R.idx + azcount1 - 1, (        elev0.t ) * ( az1R.t ),        r );

	l->delay = uint8_t( roundf( left_delay ) );
	r->delay = uint8_t( roundf( right_delay ) );
}

static float convolve( const gghHRIR * hrir, const float * history, size_t history_size, size_t read_pos ) {
	float out = 0.0f;
	for( size_t j = 0; j < array_size( hrir->taps ); j++ ) {
		out += hrir->taps[ j ] * history[ ( read_pos - j ) % history_size ];
	}
	return out;
}

void ggh_binauralize( gghSourceState * state, gghVec3 source_pos, const float * mono, size_t num_frames, float * stereo ) {
	if( num_frames == 0 )
		return;

	gghVec3 to_source = normalize_or_0( source_pos - listener.pos );
	gghVec3 right = cross( listener.forward, listener.up );
	float x =  dot( to_source, right );
	float y =  dot( to_source, listener.up );
	float z = -dot( to_source, listener.forward );

	gghHRIR hrir_l, hrir_r;
	bilerp_hrir( asinf( clamp11( y ) ), atan2f( x, -z ), &hrir_l, &hrir_r );

	// Abruptly switching filters causes audible clicking, so blend the previous and current filters
	// over (up to) 64 samples
	size_t blend_samples = 0;
	if( state->has_prev && ( hrir_l != state->prev_l || hrir_r != state->prev_r ) ) {
		blend_samples = min2( num_frames, size_t( 64 ) );
	}

	size_t w = state->cursor;
	size_t history_size = sizeof( state->history ) / sizeof( state->history[ 0 ] );
	for( size_t i = 0; i < num_frames; i++ ) {
		// Keep a ring buffer of historical input samples. Convolution needs the previous
		// filter-size samples, plus however many samples were delayed by the ITD.
		state->history[ w % history_size ] = mono[ i ];

		float l = convolve( &hrir_l, state->history, history_size, w - hrir_l.delay );
		float r = convolve( &hrir_r, state->history, history_size, w - hrir_r.delay );
		if( i < blend_samples ) {
			float const t = float( i + 1 ) / float( blend_samples );
			l = lerp( convolve( &state->prev_l, state->history, history_size, w - state->prev_l.delay ), t, l );
			r = lerp( convolve( &state->prev_r, state->history, history_size, w - state->prev_r.delay ), t, r );
		}

		stereo[ i * 2 + 0 ] = l;
		stereo[ i * 2 + 1 ] = r;
		w = ( w + 1 ) % history_size;
	}
	state->cursor = w;

	state->has_prev = true;
	state->prev_l = hrir_l;
	state->prev_r = hrir_r;
}
