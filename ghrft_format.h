#pragma once

#include <stdint.h>

enum {
	GGH_SECTION_ELEVS,
	GGH_SECTION_TAPS,
	GGH_SECTION_DELAYS,
	GGH_SECTION_COUNT
};

struct gghSection { uint32_t offset; uint32_t size; };

struct gghHeader {
	uint8_t magic[ 8 ];
	uint32_t sample_rate;
	uint32_t taps_per_hrir;
	gghSection sections[ GGH_SECTION_COUNT ];
};

constexpr const uint8_t GGHRTF_MAGIC[ sizeof( gghHeader::magic ) ] = { 'G', 'G', 'H', 'R', 'T', 'F', 'v', '1' };
