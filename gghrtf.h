#pragma once

#include <stddef.h>
#include <stdint.h>

struct gghVec3 { float x, y, z; };
struct gghStereoSample { float l, r; };
template< typename T > struct gghSpan { T * ptr; size_t n; };

constexpr size_t GGHRTF_MAX_HRIR_SIZE = 128;

struct gghContext {
	uint32_t sample_rate;

	// These fields represent a set of directions, or a a grid of points on a sphere, each having
	// their own HRIR (float[taps_per_hrir]) and ITD
	uint8_t taps_per_hrir;
	gghSpan< const uint16_t > azimuths_per_elevation;
	gghSpan< const float > taps;
	gghSpan< const uint8_t > delays;

	struct {
		gghVec3 pos;
		gghVec3 forward, up;
	} listener;
};

// Consider this an opaque struct that you just initialize to zero for each new source
struct gghSourceState {
	// A ring buffer of historical input samples, convolution needs needs the previous filter-size
	// samples, plus however many samples were delayed by the ITD
	float history[ 256 ];
	size_t cursor;

	// Switching filters abruptly causes clicking artifacts, so we blend between the previous and
	// current filters
	bool has_prev;
	gghStereoSample prev_hrir[ GGHRTF_MAX_HRIR_SIZE ];
	uint8_t prev_delay_l, prev_delay_r;
};

bool ggh_init( gghContext * ctx, const void * data, size_t size );
void ggh_set_listener( gghContext * ctx, gghVec3 pos, gghVec3 forward, gghVec3 up );
void ggh_binauralize( const gghContext * ctx, gghSourceState * state, gghVec3 source_pos,
	const float * in_mono, float * out_stereo, size_t num_frames );

