#include "gghrtf.h"

#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

template< typename T, size_t N >
constexpr size_t array_size( const T ( & )[ N ] ) { return N; }

template< typename T, typename M, size_t N >
constexpr size_t array_size( const M ( T::* )[ N ] ) { return N; }

#include "gghrtf_data.h"

static constexpr float PI = float( M_PI );
static constexpr float InvPI = float( 1.0 / M_PI );

static constexpr float DelayScale = 0.25f; // Convert 6.2 fixed to float
static constexpr size_t kMaxDelay = 256 * DelayScale;
static_assert( array_size( &gghSourceState::input_history ) == kMaxDelay );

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
	return indexify( ( elevation + PI / 2.0f ) * InvPI * float( n - 1 ) ); // [-pi/2, pi/2] -> [0, n-1]
}

static gghIndexAndBlend azimuth_index( size_t n, float azimuth ) {
	gghIndexAndBlend b = indexify( ( azimuth + PI ) * ( InvPI * 0.5f ) * float( n ) ); // [-pi, pi] -> [0, n]
	b.idx %= n; // n (i.e. 360deg) -> 0
	return b;
}

static bool operator!=( const gghHRIR & a, const gghHRIR & b ) {
	return a.delay != b.delay || memcmp( a.taps, b.taps, sizeof( a.taps ) ) != 0;
}

static float blend( size_t ir_base, size_t az_count, size_t azimuth_offset, float weight, gghHRIR * out ) {
	constexpr float Dequantize = 1.0f / 32767.0f; // s16 -> [-1-eps, 1]

	size_t idx = ir_base + azimuth_offset % az_count;
	const gghHRIR16 * src = &hrirs[ idx ];
	for( size_t i = 0; i < array_size( out->taps ); i++ ) {
		out->taps[ i ] += src->taps[ i ] * ( Dequantize * weight );
	}
	return src->delay * DelayScale * weight;
}

static void bilerp_hrir( float elevation, float azimuth, gghHRIR * l, gghHRIR * r ) {
	gghIndexAndBlend elev0 = elevation_index( array_size( elevations ), elevation );
	size_t elev1 = min2( elev0.idx + 1, array_size( elevations ) - 1 );

	size_t ir0 = elevations[ elev0.idx ].base_hrir;
	size_t ir1 = elevations[ elev1 ].base_hrir;

	size_t azcount0 = elevations[ elev0.idx ].azimuths;
	size_t azcount1 = elevations[ elev1 ].azimuths;

	gghIndexAndBlend az0L = azimuth_index( azcount0, azimuth );
	gghIndexAndBlend az1L = azimuth_index( azcount1, azimuth );
	gghIndexAndBlend az0R = { ( azcount0 - az0L.idx ) % azcount0, az0L.t }; // Mirror left to right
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

// Accumulates the convolution between the input and HRIR for a single input sample
static void convolve( gghSourceState * s, const gghHRIR & l, const gghHRIR & r, size_t i, float sl, float sr ) {
	for( size_t j = 0; j < array_size( l.taps ); j++ ) {
		s->accum_l[ i + j ] += l.taps[ j ] * sl;
		s->accum_r[ i + j ] += r.taps[ j ] * sr;
	}
}

void ggh_binauralize( const gghListener & listener, gghSourceState * state, gghVec3 source_pos, float gain, const float * mono, size_t num_frames, float * interleaved_stereo ) {
	if( num_frames == 0 )
		return;

	bool changed;
	{
		gghVec3 to_source = normalize_or_0( source_pos - listener.pos );
		gghVec3 right = cross( listener.forward, listener.up );
		float x =  dot( to_source, right );
		float y =  dot( to_source, listener.up );
		float z = -dot( to_source, listener.forward );

		gghHRIR hrir_l, hrir_r;
		bilerp_hrir( asinf( clamp11( y ) ), atan2f( x, -z ), &hrir_l, &hrir_r );

		// Abruptly switching filters causes audible clicking, so blend the previous and current filters
		// over (up to) kBlendSamples samples
		changed = state->has_prev && ( hrir_l != state->cur_l || hrir_r != state->cur_r || gain != state->cur_gain );
		if( changed ) {
			state->old_l = state->cur_l;
			state->old_r = state->cur_r;
			state->old_gain = state->cur_gain;
		}

		state->cur_l = hrir_l;
		state->cur_r = hrir_r;
		state->cur_gain = gain;
	}

	size_t pos = 0;
	while( pos < num_frames ) {
		constexpr size_t kBlendSamples = 64;
		constexpr size_t kBlockSize = 64;
		static_assert( kBlockSize >= kBlendSamples );
		static_assert( array_size( &gghSourceState::accum_l ) == array_size( &gghHRIR::taps ) + kBlockSize );
		static_assert( array_size( &gghSourceState::accum_l ) == array_size( &gghSourceState::accum_r ) );

		size_t n = min2( num_frames - pos, kBlockSize );

		float input[ kMaxDelay + kBlockSize ]; // Prepend kMaxDelay samples to the current input block
		for( size_t i = 0; i < kMaxDelay; i++ ) {
			input[ i ] = state->input_history[ i ];
		}
		for( size_t i = 0; i < n; i++ ) {
			input[ kMaxDelay + i ] = mono[ pos + i ];
		}

		size_t blend_samples = pos == 0 && changed ? min2( n, size_t( kBlendSamples ) ) : 0;
		for( size_t i = 0; i < n; i++ ) {
			float t = blend_samples == 0 ? 1.0f : min2( float( i ) / float( blend_samples ), 1.0f );
			float og = lerp( state->old_gain, t, 0.0f );
			float ng = lerp( 0.0f, t, state->cur_gain );
			if( og > 0.0f ) {
				convolve( state, state->old_l, state->old_r, i, input[ kMaxDelay - state->old_l.delay + i ] * og, input[ kMaxDelay - state->old_r.delay + i ] * og );
			}
			if( ng > 0.0f ) {
				convolve( state, state->cur_l, state->cur_r, i, input[ kMaxDelay - state->cur_l.delay + i ] * ng, input[ kMaxDelay - state->cur_r.delay + i ] * ng );
			}
		}

		for( size_t i = 0; i < n; i++ ) {
			interleaved_stereo[ ( pos + i ) * 2 + 0 ] = state->accum_l[ i ];
			interleaved_stereo[ ( pos + i ) * 2 + 1 ] = state->accum_r[ i ];
		}

		for( size_t i = 0; i < array_size( &gghHRIR::taps ); i++ ) {
			state->accum_l[ i ] = state->accum_l[ n + i ];
			state->accum_r[ i ] = state->accum_r[ n + i ];
		}
		for( size_t i = 0; i < n; i++ ) {
			size_t idx = i + array_size( &gghHRIR::taps );
			state->accum_l[ idx ] = 0.0f;
			state->accum_r[ idx ] = 0.0f;
		}
		for( size_t i = 0; i < kMaxDelay; i++ ) {
			state->input_history[ i ] = input[ n + i ];
		}

		pos += n;
	}

	state->has_prev = true;
}

uint32_t ggh_baked_sample_rate() {
	return sample_rate;
}
