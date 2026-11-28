#include "gghrtf.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <numbers>
#include <numeric>
#include <ranges>
#include <span>
#include <stdexcept>
#include <vector>

namespace gghrtf {
namespace {

/* ---- minimal helpers (replacing OpenAL-soft's gsl/numeric deps) ---- */

template<typename R, typename T> [[nodiscard]] constexpr
R saturating_cast(const T val) noexcept
{
    if constexpr(std::is_integral_v<R> && std::floating_point<T>)
    {
        if(std::isnan(val)) return R{0};
        if(val >= static_cast<T>(std::numeric_limits<R>::max())) return std::numeric_limits<R>::max();
        if(val <= static_cast<T>(std::numeric_limits<R>::min())) return std::numeric_limits<R>::min();
        return static_cast<R>(val);
    }
    else
        return static_cast<R>(val);
}

template<typename R, typename T> requires(std::is_integral_v<R> && std::floating_point<T>)
[[nodiscard]] constexpr R saturating_round(const T val) noexcept
{ return saturating_cast<R>(std::round(val)); }

/* ---- internal constants ---- */

constexpr unsigned MAX_HRIR_DELAY = HISTORY_LENGTH - 1;
constexpr unsigned HRIR_DELAY_FRAC_BITS = 2u;
constexpr unsigned HRIR_DELAY_FRAC_ONE = 1u << HRIR_DELAY_FRAC_BITS;
constexpr unsigned MAX_HRTF_SAMPLE_RATE = 0xff'ff'ffu;

using U8x2 = std::array<std::uint8_t, 2>;
using HrirSpan = std::span<std::array<float, 2>, HRIR_LENGTH>;
using ConstHrirSpan = std::span<const std::array<float, 2>, HRIR_LENGTH>;

/* ---- vec3 helpers ---- */

Vec3 operator-(const Vec3 &a, const Vec3 &b) { return {a.x-b.x, a.y-b.y, a.z-b.z}; }
float dot(const Vec3 &a, const Vec3 &b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
Vec3 cross(const Vec3 &a, const Vec3 &b)
{ return {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x}; }
float length(const Vec3 &v) { return std::sqrt(dot(v, v)); }
Vec3 normalize(const Vec3 &v)
{
    float const len = length(v);
    return len > 0.0f ? Vec3{v.x/len, v.y/len, v.z/len} : v;
}

/* Slices a Section of the file into a span of T. Returns empty on failure. */
template<typename T>
std::span<T> decode_section(std::span<std::uint8_t> data, const Section &sec)
{
    if(sec.offset + sec.size > data.size())
        return {};
    if(sec.size % sizeof(T) != 0)
        return {};
    return {reinterpret_cast<T*>(data.data() + sec.offset), sec.size / sizeof(T)};
}

bool load_image(std::span<std::uint8_t> data, HrtfData &out)
{
    if(data.size() < sizeof(Header))
        return false;

    const Header *hdr = reinterpret_cast<const Header*>(data.data());
    if(std::memcmp(hdr->magic, "GHRTF01\0", sizeof(hdr->magic)) != 0)
        return false;
    if(hdr->version != 1u)
        return false;

    out = HrtfData{};
    out.sample_rate = hdr->sample_rate;
    out.ir_size = hdr->ir_size;
    out.fields = decode_section<HrtfData::Field>(data, hdr->sections[SECTION_FIELDS]);
    out.elevs = decode_section<HrtfData::Elevation>(data, hdr->sections[SECTION_ELEVS]);
    out.coeffs = decode_section<HrirArray>(data, hdr->sections[SECTION_COEFFS]);
    out.delays = decode_section<U8x2>(data, hdr->sections[SECTION_DELAYS]);

    return !out.fields.empty() && !out.elevs.empty() && !out.coeffs.empty()
        && !out.delays.empty();
}

/* ---- HRIR interpolation (bilinear between 4 grid neighbours) ---- */

struct IdxBlend { unsigned idx; float blend; };

IdxBlend calc_ev_index(unsigned evcount, float ev)
{
    ev = (std::numbers::inv_pi_v<float>*ev + 0.5f) * float(evcount-1);
    unsigned const idx = saturating_cast<unsigned>(ev);
    return {std::min(idx, evcount-1u), ev-float(idx)};
}

IdxBlend calc_az_index(unsigned azcount, float az)
{
    az = (std::numbers::inv_pi_v<float>*0.5f*az + 1.0f) * float(azcount);
    unsigned const idx = saturating_cast<unsigned>(az);
    return {idx%azcount, az-float(idx)};
}

void blend_hrir(std::array<ConstHrirSpan, 4> const &hrirs,
    std::array<float, 4> const &blend, HrirSpan out)
{
    for(std::size_t i = 0;i < HRIR_LENGTH;i++)
    {
        out[i][0] = 0.0f;
        out[i][1] = 0.0f;
    }
    for(std::size_t c = 0;c < 4;c++)
    {
        float const mult = blend[c];
        for(std::size_t i = 0;i < HRIR_LENGTH;i++)
        {
            out[i][0] += hrirs[c][i][0] * mult;
            out[i][1] += hrirs[c][i][1] * mult;
        }
    }
}

/* ---- polyphase Resampler (for rate conversion) ---- */

struct Resampler {
    unsigned p{}, q{}, m{}, l{};
    std::vector<double> f;

    static double bessel_i0(double x)
    {
        double const x2 = x/2.0;
        double term = 1.0, sum = 1.0, last = 0.0;
        int k = 1;
        do { double const y = x2/k; ++k; last = sum; term *= y*y; sum += term; } while(sum != last);
        return sum;
    }
    static double sinc(double x)
    {
        if(std::abs(x) < 1e-9) return 1.0;
        return std::sin(std::numbers::pi*x) / (std::numbers::pi*x);
    }
    static double kaiser(double beta, double k, double b0)
    {
        if(!(k >= -1.0 && k <= 1.0)) return 0.0;
        return bessel_i0(beta * std::sqrt(1.0 - k*k)) / b0;
    }
    static unsigned kaiser_order(double rejection, double transition)
    {
        double const w_t = 2.0 * std::numbers::pi * transition;
        if(rejection > 21.0) return unsigned(std::ceil((rejection - 7.95) / (2.285 * w_t)));
        return unsigned(std::ceil(5.79 / w_t));
    }
    static double kaiser_beta(double rejection)
    {
        if(rejection > 50.0) return 0.1102 * (rejection - 8.7);
        if(rejection >= 21.0)
            return (0.5842 * std::pow(rejection - 21.0, 0.4)) + (0.07886 * (rejection - 21.0));
        return 0.0;
    }
    static double sinc_filter(unsigned l, double beta, double b0, double gain, double cutoff,
        unsigned i)
    {
        double const x = double(i) - l;
        return kaiser(beta, x/l, b0) * 2.0 * gain * cutoff * sinc(2.0 * cutoff * x);
    }

    void init(unsigned src_rate, unsigned dst_rate)
    {
        unsigned const gcd = std::gcd(src_rate, dst_rate);
        p = dst_rate / gcd;
        q = src_rate / gcd;
        double cutoff, width;
        if(p > q) { cutoff = 0.47 / p; width = 0.03 / p; }
        else      { cutoff = 0.47 / q; width = 0.03 / q; }
        unsigned const l_ = (kaiser_order(180.0, width)+1u) / 2u;
        double const beta = kaiser_beta(180.0);
        double const b0 = bessel_i0(beta);
        m = l_*2u + 1u;
        l = l_;
        f.resize(m);
        for(unsigned i = 0;i < m;i++)
            f[i] = sinc_filter(l, beta, b0, p, cutoff, i);
    }

    void process(std::span<const double> in, std::span<double> out) const
    {
        if(out.empty()) return;
        std::span<const double> const ff = std::span<const double>{f};
        std::size_t const pp = p, qq = q, mm = m;
        std::size_t ll = l;
        for(std::size_t oi = 0;oi < out.size();oi++)
        {
            std::size_t j_s = ll / pp;
            std::size_t j_f = ll % pp;
            ll += qq;
            if(j_f >= mm) { out[oi] = 0.0; continue; }
            std::size_t filt_len = (mm - j_f - 1)/pp + 1;
            if(j_s+1 > in.size())
            {
                std::size_t const skip = std::min(j_s+1-in.size(), filt_len);
                j_f += pp*skip;
                j_s -= skip;
                filt_len -= skip;
            }
            if(filt_len == 0 || j_s+1 > in.size()) { out[oi] = 0.0; continue; }
            std::size_t const start = j_s+1 - std::min(j_s+1, filt_len);
            double acc = 0.0;
            for(std::size_t k = 0;k < std::min(j_s+1, filt_len);k++)
            {
                acc += ff[j_f]*in[start+k];
                j_f += pp;
            }
            out[oi] = acc;
        }
    }
};

bool resample_hrtf(HrtfData &hrtf, unsigned devrate)
{
    if(devrate > MAX_HRTF_SAMPLE_RATE)
        return false;
    if(hrtf.sample_rate == devrate)
        return true;

    std::array<std::array<double, HRIR_LENGTH>, 2> inout = {};
    Resampler rs = {};
    rs.init(hrtf.sample_rate, devrate);
    for(std::size_t ci = 0;ci < hrtf.coeffs.size();ci++)
    {
        HrirArray &coeffs = const_cast<HrirArray&>(hrtf.coeffs[ci]);
        for(std::size_t i = 0;i < HRIR_LENGTH;i++)
        {
            inout[0][i] = coeffs[i][0];
            inout[1][i] = coeffs[i][1];
        }
        rs.process(inout[0], inout[1]);
        for(std::size_t i = 0;i < HRIR_LENGTH;i++)
            coeffs[i][0] = static_cast<float>(inout[1][i]);
        for(std::size_t i = 0;i < HRIR_LENGTH;i++)
            inout[0][i] = coeffs[i][1];
        rs.process(inout[0], inout[1]);
        for(std::size_t i = 0;i < HRIR_LENGTH;i++)
            coeffs[i][1] = static_cast<float>(inout[1][i]);
    }

    float max_delay = 0.0f;
    std::vector<float> new_delays(hrtf.delays.size()*2);
    float const rate_scale = float(devrate) / float(unsigned{hrtf.sample_rate});
    for(std::size_t i = 0;i < hrtf.delays.size();i++)
    {
        for(std::size_t e = 0;e < 2;e++)
        {
            float const ret = std::round(float(hrtf.delays[i][e]) * rate_scale)
                / float{HRIR_DELAY_FRAC_ONE};
            new_delays[i*2+e] = ret;
            max_delay = std::max(max_delay, ret);
        }
    }

    float delay_scale = float{HRIR_DELAY_FRAC_ONE};
    if(max_delay > MAX_HRIR_DELAY)
        delay_scale *= float{MAX_HRIR_DELAY} / max_delay;

    U8x2 *delays = const_cast<U8x2*>(hrtf.delays.data());
    for(std::size_t i = 0;i < hrtf.delays.size();i++)
        for(std::size_t e = 0;e < 2;e++)
            delays[i][e] = saturating_round<std::uint8_t>(new_delays[i*2+e]*delay_scale);

    std::uint8_t const new_ir_size = saturating_round<std::uint8_t>(float(hrtf.ir_size) * rate_scale);
    hrtf.ir_size = std::min(std::uint8_t{HRIR_LENGTH}, new_ir_size);
    hrtf.sample_rate = devrate & 0xff'ff'ff;
    return true;
}

} /* namespace */

/* ---- HRIR interpolation for a direction ---- */

void HrtfData::get_coeffs(const float elevation, const float azimuth,
    const std::span<std::array<float, 2>, HRIR_LENGTH> out_coeffs,
    const std::span<unsigned, 2> out_delays) const noexcept
{
    /* fields.front() is the farthest field (distance = infinity). */
    Field const &fld = fields[0];

    IdxBlend const elev0 = calc_ev_index(fld.ev_count, elevation);
    std::size_t const elev1 = std::min(std::size_t{elev0.idx+1u}, std::size_t{fld.ev_count-1u});
    std::size_t const ir0 = elevs[elev0.idx].ir_offset;
    std::size_t const ir1 = elevs[elev1].ir_offset;

    IdxBlend const az0 = calc_az_index(elevs[elev0.idx].az_count, azimuth);
    IdxBlend const az1 = calc_az_index(elevs[elev1].az_count, azimuth);

    std::array<std::size_t, 4> const idx = {
        ir0 + az0.idx,
        ir0 + ((az0.idx+1) % elevs[elev0.idx].az_count),
        ir1 + az1.idx,
        ir1 + ((az1.idx+1) % elevs[elev1].az_count)};

    std::array<float, 4> const blend = {
        (1.0f-elev0.blend) * (1.0f-az0.blend),
        (1.0f-elev0.blend) * (     az0.blend),
        (     elev0.blend) * (1.0f-az1.blend),
        (     elev0.blend) * (     az1.blend)};

    float d = delays[idx[0]][0]*blend[0] + delays[idx[1]][0]*blend[1]
        + delays[idx[2]][0]*blend[2] + delays[idx[3]][0]*blend[3];
    out_delays[0] = saturating_round<unsigned>(d * float{1.0f/HRIR_DELAY_FRAC_ONE});

    d = delays[idx[0]][1]*blend[0] + delays[idx[1]][1]*blend[1]
        + delays[idx[2]][1]*blend[2] + delays[idx[3]][1]*blend[3];
    out_delays[1] = saturating_round<unsigned>(d * float{1.0f/HRIR_DELAY_FRAC_ONE});

    std::array<ConstHrirSpan, 4> const hrirs = {
        ConstHrirSpan{coeffs[idx[0]]},
        ConstHrirSpan{coeffs[idx[1]]},
        ConstHrirSpan{coeffs[idx[2]]},
        ConstHrirSpan{coeffs[idx[3]]}};
    blend_hrir(hrirs, blend, out_coeffs);
}

/* ---- processing ---- */

void hrtf_process(const HrtfData *data, HrtfState *state,
    const float *in, float *out, const unsigned num_frames,
    const Vec3 &source_pos, const Vec3 &listener_pos, const Vec3 &forward, const Vec3 &up)
{
    if(num_frames == 0)
        return;

    /* Direction to the source in listener space (x = right, y = up, z = back). */
    Vec3 const to_source = normalize(source_pos - listener_pos);
    Vec3 const right = cross(forward, up);

    float const x =  dot(to_source, right);
    float const y =  dot(to_source, up);
    float const z = -dot(to_source, forward);

    /* Select the HRIR for this direction. */
    float const ev = std::asin(std::clamp(y, -1.0f, 1.0f));
    float const az = std::atan2(x, -z);
    HrirArray coeffs = {};
    std::array<unsigned, 2> delay = {};
    data->get_coeffs(ev, az, std::span{coeffs}, std::span{delay});
    unsigned const ir_size = std::min(unsigned{data->ir_size}, unsigned{HRIR_LENGTH});

    std::size_t const ldelay = std::size_t{HISTORY_LENGTH} - delay[0];
    std::size_t const rdelay = std::size_t{HISTORY_LENGTH} - delay[1];

    std::size_t offset = 0;
    while(offset < num_frames)
    {
        std::size_t const chunk = std::min(std::size_t{num_frames} - offset, std::size_t{HRIR_LENGTH});
        for(std::size_t i = 0;i < chunk;i++)
        {
            std::size_t const w = offset + i;
            float const insample = in[w];
            state->history[w % HISTORY_LENGTH] = insample;

            std::size_t lidx = (w + ldelay) % HISTORY_LENGTH;
            std::size_t ridx = (w + rdelay) % HISTORY_LENGTH;
            std::array<float, 2> accum = {};
            for(std::size_t j = 0;j < ir_size;j++)
            {
                accum[0] += coeffs[j][0] * state->history[lidx];
                accum[1] += coeffs[j][1] * state->history[ridx];
                ++lidx; ++ridx;
                if(lidx == HISTORY_LENGTH) lidx = 0;
                if(ridx == HISTORY_LENGTH) ridx = 0;
            }
            out[w*2+0] = accum[0];
            out[w*2+1] = accum[1];
        }
        offset += chunk;
    }
}

/* ---- API ---- */

bool hrtf_load(HrtfData *out, void *data, const unsigned size, const unsigned sample_rate)
{
    if(!out || !data || size == 0 || sample_rate == 0)
    {
        std::fprintf(stderr, "gghrtf: hrtf_load: invalid arguments\n");
        std::abort();
    }

    *out = HrtfData{};
    if(!load_image(std::span{static_cast<std::uint8_t*>(data), size}, *out))
        return false;
    return resample_hrtf(*out, sample_rate);
}

} /* namespace gghrtf */