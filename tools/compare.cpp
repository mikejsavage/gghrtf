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

    /* A mono source at the origin. */
    ALuint src = 0;
    alGenSources(1, &src);
    alSourcei(src, AL_SOURCE_RELATIVE, AL_TRUE);
    alSource3f(src, AL_POSITION, 0.0f, 0.0f, 0.0f);
    alSourcei(src, AL_LOOPING, AL_FALSE);
    alSourcei(src, AL_BUFFER, 0);

    std::vector<float> in = std::vector<float>(frames);
    for(unsigned i = 0;i < frames;i++)
    {
        const float t = float(i) / rate;
        in[i] = 0.5f * std::sin(2.0f * std::numbers::pi_v<float> * 220.0f * t);
    }

    /* Render through OpenAL-soft. */
    std::vector<float> soft = std::vector<float>(frames * 2);
    ALuint buf = 0;
    alGenBuffers(1, &buf);
    alBufferData(buf, AL_FORMAT_MONO_FLOAT32, in.data(), frames*sizeof(float), rate);
    alSourcei(src, AL_BUFFER, buf);
    alSourcePlay(src);
    alcRenderSamplesSOFT(dev, soft.data(), frames);
    alSourceStop(src);

    /* Render through gghrtf. Load the image; it must stay alive for the
     * context's lifetime. */
    std::ifstream img = std::ifstream{argv[1], std::ios::binary | std::ios::ate};
    std::vector<std::uint8_t> image(static_cast<std::size_t>(img.tellg()));
    img.seekg(0);
    img.read(reinterpret_cast<char*>(image.data()), image.size());

    gghrtf::HrtfData data = {};
    if(!gghrtf::hrtf_load(&data, image.data(), image.size(), rate))
    {
        std::fprintf(stderr, "hrtf_load failed\n");
        return 1;
    }
    gghrtf::HrtfState state = {};
    std::vector<float> mine = std::vector<float>(frames * 2);
    const gghrtf::Vec3 source_pos = {0.0f, 0.0f, -1.0f};
    const gghrtf::Vec3 listener_pos = {0.0f, 0.0f, 0.0f};
    const gghrtf::Vec3 forward = {0.0f, 0.0f, -1.0f};
    const gghrtf::Vec3 up = {0.0f, 1.0f, 0.0f};
    gghrtf::hrtf_process(&data, &state, in.data(), mine.data(), frames,
        source_pos, listener_pos, forward, up);

    /* Compare. */
    double se = 0.0, ref = 0.0, peak = 0.0;
    for(unsigned i = 0;i < frames*2;i++)
    {
        const double d = double(mine[i]) - soft[i];
        se += d*d;
        ref += double(soft[i])*soft[i];
        peak = std::max(peak, std::abs(d));
    }
    const double n = double(frames*2);
    std::printf("rms(soft)=%.5f rms(mine)=%.5f\n",
        std::sqrt(ref/n), std::sqrt((ref+se)/n));
    std::printf("diff rms=%.6f peak=%.6f  (rel %.3f%%)\n",
        std::sqrt(se/n), peak, 100.0*std::sqrt(se/ref));

    alDeleteBuffers(1, &buf);
    alDeleteSources(1, &src);
    alcMakeContextCurrent(nullptr);
    alcDestroyContext(context);
    alcCloseDevice(dev);
    return 0;
}