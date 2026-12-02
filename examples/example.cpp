/* gghrtf example: move a mono source in a circle around the listener and play
 * it in real time through SDL3. */

#include "gghrtf.h"

#include <SDL3/SDL.h>

#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <new>
#include <numbers>
#include <vector>

namespace {

/* 8 compass arrows, starting at forward (up) and going clockwise:
 * N, NE, E, SE, S, SW, W, NW. */
char const * const arrows[] = {
    "\u2B61", "\u2B67", "\u2B62", "\u2B68",
    "\u2B63", "\u2B69", "\u2B60", "\u2B66",
};

struct State {
    gghContext data = {};
    gghSourceState hrtf = {};
    float angle = 0.0f;
    float phase = 0.0f;     /* tone phase, for a continuous sine */
};

void mixCallback(void *userdata, SDL_AudioStream *stream, int additionalAmount, int /*totalAmount*/)
{
    State &s = *static_cast<State*>(userdata);
    constexpr unsigned rate = 48000;
    unsigned const frames = additionalAmount / (2 * sizeof(float));
    if(frames == 0) return;

    std::vector<float> in(frames);
    for(unsigned i = 0;i < frames;i++)
    {
        s.phase += 2.0f * std::numbers::pi_v<float> * 220.0f / rate;
        if(s.phase >= 2.0f * std::numbers::pi_v<float>) s.phase -= 2.0f * std::numbers::pi_v<float>;
        in[i] = 0.5f * std::sin(s.phase);
    }

    /* Source one metre in front, rotating counter-clockwise. */
    gghVec3 const source = {std::sin(s.angle), 0.0f, -std::cos(s.angle)};
    s.angle += 2.0f * std::numbers::pi_v<float> * frames / rate / 4.0f; /* 4s per revolution */
    if(s.angle > 2.0f * std::numbers::pi_v<float>) s.angle -= 2.0f * std::numbers::pi_v<float>;

    std::vector<float> out(frames * 2);
    ggh_binauralize(&s.data, &s.hrtf, source, in.data(), out.data(), frames);
    SDL_PutAudioStreamData(stream, out.data(), additionalAmount);
}

} /* namespace */

static volatile sig_atomic_t g_stop = 0;
static void on_sigint(int) { g_stop = 1; }

int main(int argc, char **argv)
{
    std::signal(SIGINT, on_sigint);
    const char *hrtfPath = (argc > 1) ? argv[1] : "openal-soft/hrtf/Default HRTF.mhr";
    constexpr unsigned rate = 48000;

    /* Load the GHRTF image; it must stay alive for the context's lifetime. */
    std::ifstream file = std::ifstream{hrtfPath, std::ios::binary | std::ios::ate};
    if(!file)
    {
        std::fprintf(stderr, "could not open %s\n", hrtfPath);
        return EXIT_FAILURE;
    }
    std::vector<std::uint8_t> image(static_cast<std::size_t>(file.tellg()));
    file.seekg(0);
    file.read(reinterpret_cast<char*>(image.data()), image.size());

    State s;
    if(!ggh_init(&s.data, image.data(), image.size()))
    {
        std::fprintf(stderr, "ggh_init failed\n");
        return EXIT_FAILURE;
    }
    ggh_set_listener(&s.data, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, -1.0f}, {0.0f, 1.0f, 0.0f});

    if(!SDL_Init(SDL_INIT_AUDIO))
    {
        std::fprintf(stderr, "SDL_Init failed: %s\n", SDL_GetError());
        return EXIT_FAILURE;
    }

    SDL_AudioSpec spec = {SDL_AUDIO_F32, 2, rate};
    SDL_AudioStream *stream = SDL_OpenAudioDeviceStream(SDL_AUDIO_DEVICE_DEFAULT_PLAYBACK,
        &spec, mixCallback, &s);
    if(!stream)
    {
        std::fprintf(stderr, "SDL_OpenAudioDeviceStream failed: %s\n", SDL_GetError());
        return EXIT_FAILURE;
    }

    std::printf("playing (source circles the listener). Ctrl+C to stop.\n");
    SDL_ResumeAudioStreamDevice(stream);
    while(!g_stop)
    {
        /* Show the source direction as one of 8 arrows (up = forward). */
        float const a = s.angle;
        unsigned const sector = unsigned( a / ( std::numbers::pi_v<float> / 4.0f ) + 0.5f ) % 8;
        std::printf( "\r  source %s    ", arrows[ sector ] );
        std::fflush( stdout );
        SDL_Delay( 50 );
    }
    std::printf( "\n" );
    return EXIT_SUCCESS;
}
