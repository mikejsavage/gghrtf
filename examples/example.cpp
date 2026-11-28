/* gghrtf example: generate a mono sine sweep, binauralize it, write a WAV. */

#include "gghrtf.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <new>
#include <numbers>
#include <vector>

namespace {

void writeU32(std::FILE *f, std::uint32_t v)
{
    std::fputc(v & 0xff, f);
    std::fputc((v >> 8) & 0xff, f);
    std::fputc((v >> 16) & 0xff, f);
    std::fputc((v >> 24) & 0xff, f);
}
void writeU16(std::FILE *f, std::uint16_t v)
{
    std::fputc(v & 0xff, f);
    std::fputc((v >> 8) & 0xff, f);
}

bool writeWav(const char *path, const std::vector<float> &stereo, unsigned rate)
{
    std::FILE *f = std::fopen(path, "wb");
    if(!f) { std::perror(path); return false; }

    const std::uint32_t dataBytes = std::uint32_t(stereo.size() * sizeof(float));
    const std::uint32_t riffSize = 36 + dataBytes;

    std::fwrite("RIFF", 1, 4, f); writeU32(f, riffSize);
    std::fwrite("WAVEfmt ", 1, 8, f); writeU32(f, 16);
    writeU16(f, 1);                 /* PCM            */
    writeU16(f, 2);                 /* stereo         */
    writeU32(f, rate);
    writeU32(f, rate * 2 * 4);      /* byte rate      */
    writeU16(f, 2 * 4);             /* block align    */
    writeU16(f, 32);                /* bits/sample    */
    std::fwrite("data", 1, 4, f); writeU32(f, dataBytes);
    std::fwrite(stereo.data(), sizeof(float), stereo.size(), f);

    std::fclose(f);
    return true;
}

} /* namespace */

int main(int argc, char **argv)
{
    const char *hrtfPath = (argc > 1) ? argv[1] : "openal-soft/hrtf/Default HRTF.mhr";
    const char *outPath  = (argc > 2) ? argv[2] : "build/out.wav";
    constexpr unsigned rate = 48000;
    constexpr unsigned seconds = 2;
    constexpr unsigned frames = rate * seconds;

    /* Load the GHRTF image. It must stay alive for the lifetime of the
     * context. */
    std::ifstream file = std::ifstream{hrtfPath, std::ios::binary | std::ios::ate};
    if(!file)
    {
        std::fprintf(stderr, "could not open %s\n", hrtfPath);
        return EXIT_FAILURE;
    }
    std::vector<std::uint8_t> image(static_cast<std::size_t>(file.tellg()));
    file.seekg(0);
    file.read(reinterpret_cast<char*>(image.data()), image.size());

    gghrtf::HrtfData data = {};
    if(!gghrtf::hrtf_load(&data, image.data(), image.size(), rate))
    {
        std::fprintf(stderr, "hrtf_load failed\n");
        return EXIT_FAILURE;
    }
    gghrtf::HrtfState state = {};

    std::vector<float> in(frames);
    for(unsigned i = 0;i < frames;i++)
    {
        const float t = float(i) / rate;
        /* A 220hz tone with a slow fade in/out to avoid clicks. */
        const float env = std::min(1.0f, std::min(t, seconds - t) * 4.0f);
        in[i] = env * std::sin(2.0f * std::numbers::pi_v<float> * 220.0f * t) * 0.5f;
    }

    std::vector<float> out(frames * 2);
    const gghrtf::Vec3 source_pos = {0.0f, 0.0f, -1.0f};
    const gghrtf::Vec3 listener_pos = {0.0f, 0.0f, 0.0f};
    const gghrtf::Vec3 forward = {0.0f, 0.0f, -1.0f};
    const gghrtf::Vec3 up = {0.0f, 1.0f, 0.0f};
    gghrtf::hrtf_process(&data, &state, in.data(), out.data(), frames,
        source_pos, listener_pos, forward, up);

    if(!writeWav(outPath, out, rate))
        return EXIT_FAILURE;

    std::printf("wrote %s (%u frames, stereo, %uhz)\n", outPath, frames, rate);
    return EXIT_SUCCESS;
}