#pragma once

#include <stddef.h>
#include <stdint.h>

struct gghHRIR {
	float taps[ 64 ];
	uint8_t delay;
};

// Consider this an opaque struct that you just initialize to zero for each new source
struct gghSourceState {
	float history[ 256 ];
	size_t cursor;

	bool has_prev;
	gghHRIR prev_l, prev_r;
	float prev_gain;
};

struct gghVec3 { float x, y, z; };

struct gghListener {
	gghVec3 pos;
	gghVec3 forward, up;
};

void ggh_binauralize( const gghListener & listener, gghSourceState * state, gghVec3 source_pos, float gain,
	const float * mono, size_t num_frames, float * stereo );
uint32_t ggh_baked_sample_rate();
