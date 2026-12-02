cxxflags := "-std=c++20 -O2 -Wall -Wextra -pedantic -I."

build:
    @mkdir -p build
    g++ {{cxxflags}} -c gghrtf.cpp -o build/gghrtf.o
    ar rcs libgghrtf.a build/gghrtf.o

converter:
    g++ {{cxxflags}} tools/mhr2ghrft.cpp -o build/mhr2ghrft

ghrtf: converter
    build/mhr2ghrft "openal-soft/hrtf/Default HRTF.mhr" "build/Default HRTF.ghrtf"

example: build ghrtf
    g++ {{cxxflags}} -Isdl examples/example.cpp -L. -lgghrtf sdl/libSDL3.a \
        -framework CoreAudio -framework AudioToolbox -framework CoreFoundation -framework IOKit \
        -framework Metal -framework QuartzCore -framework Cocoa -framework ForceFeedback \
        -framework GameController -framework AVFoundation -framework CoreMedia -framework CoreVideo \
        -framework Carbon -framework ApplicationServices -framework AudioUnit -framework OpenGL \
        -framework MetalKit -framework ImageIO -framework CoreGraphics -framework CoreText \
        -framework IOSurface -framework Security -framework SystemConfiguration -framework CoreServices \
        -framework Foundation -framework AppKit -framework CoreLocation -framework CoreHaptics \
        -framework CoreWLAN -framework CoreBluetooth -framework UniformTypeIdentifiers -o build/example

fuzz: ghrtf
    g++ {{cxxflags}} -Iopenal-soft/include tools/fuzz.cpp -L. -lgghrtf \
        -Lopenal-soft/build -lopenal -Wl,-rpath,openal-soft/build -o build/fuzz
    ./build/fuzz "build/Default HRTF.ghrtf" 1000

clean:
    rm -rf build libgghrtf.a
