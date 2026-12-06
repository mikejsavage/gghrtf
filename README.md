# gghrtf

[openal]: https://openal-soft.org
[mhr]: https://github.com/kcat/openal-soft/blob/master/hrtf/Default%20HRTF.mhr

gghrtf is a tiny library for binauralizing audio. It uses a sounds-good-to-me quality HRTF to
convert mono sounds to stereo.

The API is two functions backed by ~250 LOC of C++. You could very easily compile it as C if you
wanted to.

## Usage

gghrtf depends on a C++17 compiler and a libc with `memcmp`/`sqrtf`/`roundf`/`asinf`/`atan2f`.

The example/tools are C++20 and use quite a bit of STL, but should compile with `g++ blah.cpp`.

The HRTF is compiled into the library with a fixed sample rate. This repo has headers with 44.1kHz
and 48kHz HRTFs, choose one of them and rename it to `gghrtf_data.h`. Or you can grab [Default
HRTF.mhr][mhr] from OpenAL and run the converter yourself to target some other sample rate.

With `gghrtf.cpp`, `gghrtf.h`, and `gghrtf_data.h` in your repo, you can use it like so:

```cpp
assert( ggh_baked_sample_rate() == kYourEngineSampleRate );

gghListener listener = {
    .pos = gghVec3 { 0, 0, 0 },
    .forward = { 1, 0, 0 },
    .up = { 0, 0, 1 },
};

gghSourceState source_state = { };
gghVec3 source_pos = { 1, 0, 0 };
float gain = 1.0f;

const float * mono = ...; // float[ num_frames ]
size_t num_frames = ...;
float * stereo = ...; // float[ num_frames * 2 ], interleaved samples

ggh_binauralize( listener, &source_state, source_pos, gain, mono, num_frames, stereo );
```

gghrtf blends between subsequent calls to `ggh_binauralize`, so you don't have to smooth out the
gain etc yourself to prevent clicking artifacts.

## AI alert

I asked a chatbot to extract the HRTF code from [OpenAL Soft][openal]. I rewrote
pretty much all of the library code, so it is essentially identical to what I would have written
myself. The bot also wrote a fuzzer to compare against OpenAL Soft, and a converter from OpenAL's
HRTF format, which are both 100% clankware.

## License

[lgpl2.1]: LICENSE.LGPL-2.1-or-later.txt
[apache2.0]: LICENSE.Apache-2.0.txt

gghrtf is very much derived from OpenAL Soft, which is [LGPL 2.1][lgpl2.1], so gghrtf is too. The
default HRTF data is from the SADIE II database, and is provided under the [Apache 2.0][apache2.0]
license.
