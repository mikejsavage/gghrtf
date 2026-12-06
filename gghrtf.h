#pragma once

#include <stddef.h>
#include <stdint.h>

struct gghHRIR {
	float taps[ 64 ];
	uint8_t delay;
};

// State required to blend between subsequent calls to ggh_binauralize to prevent clicking
// You should treat it as opaque and initialize it to zero for new sources
struct gghSourceState {
	float input_history[ 64 ];
	float accum_l[ 64 ];
	float accum_r[ 64 ];
	size_t ring_cursor;

	bool has_prev;
	gghHRIR old_l, old_r, cur_l, cur_r;
	float old_gain, cur_gain;
};

struct gghVec3 { float x, y, z; };

struct gghListener {
	gghVec3 pos;
	gghVec3 forward, up;
};

void ggh_binauralize( const gghListener & listener, gghSourceState * state, gghVec3 source_pos, float gain,
	const float * mono, size_t num_frames, float * interleaved_stereo );
uint32_t ggh_baked_sample_rate();
