#pragma once

#include <stddef.h>
#include <stdint.h>

struct gghVec3 { float x, y, z; };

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
};

void ggh_set_listener( gghVec3 pos, gghVec3 forward, gghVec3 up );
void ggh_binauralize( gghSourceState * state, gghVec3 source_pos, const float * mono, size_t num_frames, float * stereo );
