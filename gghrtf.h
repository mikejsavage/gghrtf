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
	// A ring buffer of historical input samples. Convolution needs the previous filter-size
	// samples, plus however many samples were delayed by the ITD.
	float history[ 256 ];
	size_t cursor;

	// Switching filters abruptly causes clicking artifacts, so we blend between the previous
	// and current filters.
	bool has_prev;
	gghHRIR prev_l, prev_r;
};

void ggh_set_listener( gghVec3 pos, gghVec3 forward, gghVec3 up );
void ggh_binauralize( gghSourceState * state, gghVec3 source_pos, const float * in_mono, size_t num_frames, float * out_stereo );
