#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

/*
 * gghrtf - a small HRTF binauralizer extracted from OpenAL-soft.
 *
 * Basic usage:
 *
 *     gghrtf::HrtfData data = {};
 *     gghrtf::hrtf_load(&data, image, size, rate);
 *     gghrtf::HrtfState state = {};   // per sound, zeroed
 *     ...
 *     gghrtf::hrtf_process(&data, &state, in, out, num_frames, source, listener, forward, up);
 *
 * HrtfData is a small value type (just spans into the image); hold it for as
 * long as the image buffer is alive. Each sound has its own HrtfState (just
 * the filter history), zero-initialised. All functions are thread-safe for
 * distinct HrtfState; a single HrtfState must not be used concurrently.
 */

namespace gghrtf {

/* HRIR is 128 taps of stereo (left, right) floats. */
inline constexpr unsigned HRIR_LENGTH = 128;
using HrirArray = std::array<std::array<float, 2>, HRIR_LENGTH>;

/* History samples each HrtfState holds. */
inline constexpr unsigned HISTORY_LENGTH = 64;

struct Vec3 { float x, y, z; };

/* On-disk GHRTF layout: a header + 16-aligned sections that are a direct
 * image of the HrtfData arrays.
 */
struct Section { std::uint32_t offset; std::uint32_t size; };
enum SectionType : std::uint32_t {
    SECTION_FIELDS = 0,
    SECTION_ELEVS,
    SECTION_COEFFS,
    SECTION_DELAYS,
    SECTION_COUNT
};
struct Header {
    char magic[8];              /* "GHRTF01\0" */
    std::uint32_t version;      /* 1 */
    std::uint32_t sample_rate;
    std::uint32_t ir_size;
    std::uint32_t field_count;
    Section sections[SECTION_COUNT];
};

/* Shared HRTF data: spans into the caller-owned image buffer. */
struct HrtfData {
    struct Field { float distance; std::uint8_t ev_count; };
    struct Elevation { std::uint16_t az_count; std::uint16_t ir_offset; };

    std::span<const Field> fields;
    std::span<Elevation> elevs;
    std::span<HrirArray> coeffs;
    std::span<const std::array<std::uint8_t, 2>> delays;
    std::uint32_t sample_rate{0};
    std::uint8_t ir_size{0};

    /* HRIR coefficients + delays for a direction (radians). */
    void get_coeffs(float elevation, float azimuth,
        std::span<std::array<float, 2>, HRIR_LENGTH> coeffs,
        std::span<unsigned, 2> delays) const noexcept;
};

/* Per-sound filter state. Just the convolution history; zero-initialise it
 * (e.g. `HrtfState state = {};`) and keep it for the sound's lifetime.
 */
struct HrtfState {
    float history[HISTORY_LENGTH];
};

/*
 * Loads a GHRTF image held in memory (data, size bytes) into out. The image
 * is not copied: data must be kept alive by the caller for as long as out is
 * used. If the sample rate differs from the image's, the image is resampled
 * in place (data is modified) — so load once and share across all sounds.
 * Returns false if the data is not a valid image. Invalid arguments (null
 * data, zero size or rate) are fatal.
 */
bool hrtf_load(HrtfData *out, void *data, unsigned size, unsigned sample_rate);

/*
 * Applies the HRTF to num_frames mono samples in in, writing num_frames
 * interleaved stereo (left, right) float pairs to out, using the per-sound
 * state. source_pos, listener_pos, forward and up are world-space vectors;
 * the source direction relative to the listener selects the HRIR. Processing
 * is stateful: state->history is updated, so output is continuous.
 */
void hrtf_process(const HrtfData *data, HrtfState *state,
    const float *in, float *out, unsigned num_frames,
    const Vec3 &source_pos, const Vec3 &listener_pos, const Vec3 &forward, const Vec3 &up);

} /* namespace gghrtf */