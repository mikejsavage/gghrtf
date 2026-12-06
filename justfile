cxxflags := "-std=c++20 -O2 -Wall -Wextra -pedantic -I. -Ibuild"

build: data
    @mkdir -p build
    g++ -o build/gghrtf.o {{cxxflags}} -c gghrtf.cpp
    ar rcs libgghrtf.a build/gghrtf.o

data: converter
    build/mhr2ghrft "openal-soft/hrtf/Default HRTF.mhr" 48000 > "build/gghrtf_data.h"

release_data: converter
    build/mhr2ghrft "openal-soft/hrtf/Default HRTF.mhr" > gghrtf_data_44100Hz.h
    build/mhr2ghrft "openal-soft/hrtf/Default HRTF.mhr" 48000 > gghrtf_data_48000Hz.h

converter:
    @mkdir -p build
    g++ -o build/mhr2ghrft {{cxxflags}} tools/mhr2ghrft.cpp

example: build
    g++ -o build/example {{cxxflags}} -Isdl examples/example.cpp -L. -lgghrtf sdl/libSDL3.a \
        -framework CoreAudio -framework AudioToolbox -framework CoreFoundation -framework IOKit \
        -framework Metal -framework QuartzCore -framework Cocoa -framework ForceFeedback \
        -framework GameController -framework AVFoundation -framework CoreMedia -framework CoreVideo \
        -framework Carbon -framework ApplicationServices -framework AudioUnit -framework OpenGL \
        -framework MetalKit -framework ImageIO -framework CoreGraphics -framework CoreText \
        -framework IOSurface -framework Security -framework SystemConfiguration -framework CoreServices \
        -framework Foundation -framework AppKit -framework CoreLocation -framework CoreHaptics \
        -framework CoreWLAN -framework CoreBluetooth -framework UniformTypeIdentifiers

fuzz: build
    g++ -o build/fuzz {{cxxflags}} -Iopenal-soft/include tools/fuzz.cpp -L. -lgghrtf \
        -Lopenal-soft/build -lopenal -Wl,-rpath,openal-soft/build
    ./build/fuzz 1000

clean:
    rm -rf build libgghrtf.a
