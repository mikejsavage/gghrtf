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
    gghListener const listener = {{0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, -1.0f}, {0.0f, 1.0f, 0.0f}};
    ggh_binauralize(listener, &s.hrtf, source, 1.0f, in.data(), frames, out.data());
    SDL_PutAudioStreamData(stream, out.data(), additionalAmount);
}

} /* namespace */

static volatile sig_atomic_t g_stop = 0;
static void on_sigint(int) { g_stop = 1; }

int main()
{
    std::signal(SIGINT, on_sigint);
    constexpr unsigned rate = 48000;

    State s;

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
