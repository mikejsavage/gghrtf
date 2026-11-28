/* Compares gghrtf's HRTF output against OpenAL-soft's loopback renderer.
 *
 * Opens a loopback device with HRTF forced on, a mono source at the origin,
 * renders the same mono signal through both, and reports the difference.
 *
 * Usage: compare <gghrtf-image.ghrft>
 */

#include "gghrtf.h"

#include <AL/alc.h>
#include <AL/al.h>
#include <AL/alext.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <new>
#include <numbers>
#include <vector>

namespace {

LPALCLOOPBACKOPENDEVICESOFT alcLoopbackOpenDeviceSOFT = nullptr;
LPALCRENDERSAMPLESSOFT alcRenderSamplesSOFT = nullptr;

bool LoadProcAddresses()
{
    ALCdevice *dev = alcOpenDevice(nullptr);
    if(!dev)
    {
        std::fprintf(stderr, "alcOpenDevice failed (no default device)\n");
        return false;
    }
    alcLoopbackOpenDeviceSOFT = reinterpret_cast<LPALCLOOPBACKOPENDEVICESOFT>(
        alcGetProcAddress(dev, "alcLoopbackOpenDeviceSOFT"));
    alcRenderSamplesSOFT = reinterpret_cast<LPALCRENDERSAMPLESSOFT>(
        alcGetProcAddress(dev, "alcRenderSamplesSOFT"));
    alcCloseDevice(dev);
    return alcLoopbackOpenDeviceSOFT && alcRenderSamplesSOFT;
}

} /* namespace */

int main(int argc, char **argv)
{
    if(argc < 2)
    {
        std::fprintf(stderr, "usage: %s <gghrtf-image.ghrft>\n", argv[0]);
        return 2;
    }
    if(!LoadProcAddresses())
        return 1;

    constexpr unsigned rate = 48000;
    constexpr unsigned frames = 4800;

    /* OpenAL-soft loopback: mono in, stereo float out, HRTF forced on. The
     * attribs are passed to alcCreateContext.
     */
    ALCdevice *dev = alcLoopbackOpenDeviceSOFT(nullptr);
    if(!dev)
    {
        std::fprintf(stderr, "alcLoopbackOpenDeviceSOFT failed: 0x%x\n", alcGetError(nullptr));
        return 1;
    }
    const std::array<ALCint, 11> attribs = {
        ALC_FREQUENCY, rate,
        ALC_FORMAT_CHANNELS_SOFT, ALC_STEREO_SOFT,
        ALC_FORMAT_TYPE_SOFT, ALC_FLOAT_SOFT,
        ALC_HRTF_SOFT, ALC_HRTF_ENABLED_SOFT,
        ALC_MONO_SOURCES, 4,
        0
    };
    ALCcontext *context = alcCreateContext(dev, attribs.data());
    if(!context || !alcMakeContextCurrent(context))
    {
        std::fprintf(stderr, "alcCreateContext failed: 0x%x\n", alcGetError(dev));
        alcCloseDevice(dev);
        return 1;
    }

    /* A mono source, moved around the listener for each test position. */
    ALuint src = 0;
    alGenSources(1, &src);
    alSourcei(src, AL_SOURCE_RELATIVE, AL_TRUE);
    alSourcei(src, AL_LOOPING, AL_FALSE);
    alSourcei(src, AL_BUFFER, 0);

    std::vector<float> in = std::vector<float>(frames);
    for(unsigned i = 0;i < frames;i++)
    {
        const float t = float(i) / rate;
        in[i] = 0.5f * std::sin(2.0f * std::numbers::pi_v<float> * 220.0f * t);
    }

    ALuint buf = 0;
    alGenBuffers(1, &buf);
    alBufferData(buf, AL_FORMAT_MONO_FLOAT32, in.data(), frames*sizeof(float), rate);
    alSourcei(src, AL_BUFFER, buf);

    /* Load the gghrtf image. */
    std::ifstream img = std::ifstream{argv[1], std::ios::binary | std::ios::ate};
    std::vector<std::uint8_t> image(static_cast<std::size_t>(img.tellg()));
    img.seekg(0);
    img.read(reinterpret_cast<char*>(image.data()), image.size());

    gghContext data = {};
    if(!ggh_init(&data, image.data(), image.size()))
    {
        std::fprintf(stderr, "ggh_init failed\n");
        return 1;
    }
    ggh_set_listener(&data, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, -1.0f}, {0.0f, 1.0f, 0.0f});

    /* A few source positions around the listener, to exercise direction
     * selection. Includes off-grid directions (not exactly on the 2-degree
     * azimuth / elevation grid) to exercise the bilinear interpolation. */
    gghVec3 const positions[] = {
        {  0.0f,  0.0f, -1.0f },   /* front (on-grid)      */
        { -1.0f,  0.0f,  0.0f },   /* left (on-grid)       */
        {  1.0f,  0.0f,  0.0f },   /* right (on-grid)      */
        {  0.0f,  0.0f,  1.0f },   /* behind (on-grid)     */
        {  0.0f,  1.0f,  0.0f },   /* above (on-grid)      */
        {  0.589f,  0.208f, -0.781f },  /* az 37, el 12 (off-grid) */
        { -0.342f,  0.174f, -0.924f },  /* az -20, el 10 (off-grid) */
        {  0.174f, -0.087f,  0.981f },  /* az 170, el -5 (off-grid, behind-ish) */
    };

    int failures = 0;
    for(unsigned p = 0;p < sizeof(positions)/sizeof(positions[0]);p++)
    {
        /* Render through OpenAL-soft at this position. */
        alSource3f(src, AL_POSITION, positions[p].x, positions[p].y, positions[p].z);
        std::vector<float> soft = std::vector<float>(frames * 2);
        alSourcePlay(src);
        alcRenderSamplesSOFT(dev, soft.data(), frames);
        alSourceStop(src);

        /* Render through gghrtf in chunks (exercises the stateful cursor). */
        gghSourceState state = {};
        std::vector<float> mine = std::vector<float>(frames * 2);
        constexpr unsigned chunk = 64;
        for(unsigned off = 0;off < frames;off += chunk)
        {
            unsigned const n = std::min(chunk, frames - off);
            ggh_binauralize(&data, &state, positions[p], in.data()+off, mine.data()+off*2, n);
        }

        double se = 0.0, ref = 0.0, peak = 0.0;
        for(unsigned i = 0;i < frames*2;i++)
        {
            const double d = double(mine[i]) - soft[i];
            se += d*d;
            ref += double(soft[i])*soft[i];
            peak = std::max(peak, std::abs(d));
        }
        const double n = double(frames*2);
        std::printf("pos %u: rms(soft)=%.5f rms(mine)=%.5f diff=%.6f (rel %.3f%%)\n",
            p, std::sqrt(ref/n), std::sqrt((ref+se)/n), std::sqrt(se/n),
            100.0*std::sqrt(se/ref));
        if(ref > 1e-9 && std::sqrt(se/ref) > 0.10)
            failures++;
    }

    alDeleteBuffers(1, &buf);
    alDeleteSources(1, &src);
    alcMakeContextCurrent(nullptr);
    alcDestroyContext(context);
    alcCloseDevice(dev);
    return failures ? 1 : 0;
}
