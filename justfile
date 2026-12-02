cxxflags := "-std=c++20 -O2 -Wall -Wextra -pedantic -I."

build:
    @mkdir -p build
    g++ -o build/gghrtf.o {{cxxflags}} -c gghrtf.cpp
    ar rcs libgghrtf.a build/gghrtf.o

converter:
    g++ -o build/mhr2ghrft {{cxxflags}} tools/mhr2ghrft.cpp

ghrtf: converter
    build/mhr2ghrft "openal-soft/hrtf/Default HRTF.mhr" "build/Default HRTF.ghrtf"

example: build ghrtf
    g++ -o build/example {{cxxflags}} -Isdl examples/example.cpp -L. -lgghrtf sdl/libSDL3.a \
        -framework CoreAudio -framework AudioToolbox -framework CoreFoundation -framework IOKit \
        -framework Metal -framework QuartzCore -framework Cocoa -framework ForceFeedback \
        -framework GameController -framework AVFoundation -framework CoreMedia -framework CoreVideo \
        -framework Carbon -framework ApplicationServices -framework AudioUnit -framework OpenGL \
        -framework MetalKit -framework ImageIO -framework CoreGraphics -framework CoreText \
        -framework IOSurface -framework Security -framework SystemConfiguration -framework CoreServices \
        -framework Foundation -framework AppKit -framework CoreLocation -framework CoreHaptics \
        -framework CoreWLAN -framework CoreBluetooth -framework UniformTypeIdentifiers

fuzz: ghrtf
    g++ -o build/fuzz {{cxxflags}} -Iopenal-soft/include tools/fuzz.cpp -L. -lgghrtf \
        -Lopenal-soft/build -lopenal -Wl,-rpath,openal-soft/build
    ./build/fuzz "build/Default HRTF.ghrtf" 1000

clean:
    rm -rf build libgghrtf.a
