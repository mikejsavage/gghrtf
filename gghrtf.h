#pragma once

#include <stddef.h>
#include <stdint.h>

struct gghVec3 { float x, y, z; };

template< typename T > struct gghSpan { T * ptr; size_t n; };

struct gghContext {
	uint32_t sample_rate;
	uint8_t taps_per_hrir;
	gghSpan< const uint16_t > azimuths_per_elevation;
	gghSpan< const float > taps;
	gghSpan< const uint8_t > delays;

	struct {
		gghVec3 pos;
		gghVec3 forward, up;
	} listener;
};

struct gghSourceState {
	float history[ 64 ];
	float accum[ 128 * 2 ];
	size_t cursor;
};

bool ggh_init( gghContext * ctx, const void * data, size_t size );
void ggh_set_listener( gghContext * ctx, gghVec3 pos, gghVec3 forward, gghVec3 up );
void ggh_binauralize( const gghContext * ctx, gghSourceState * state, gghVec3 source_pos,
	const float * in_mono, float * out_stereo, size_t num_frames );

