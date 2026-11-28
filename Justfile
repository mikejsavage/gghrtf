# gghrtf - build with a single compiler invocation, no dependencies.
#
# Usage:
#   just build        # build the static library (libgghrtf.a) + converter
#   just example      # build the example against the library
#   just test         # convert the default .mhr, run the example, write a WAV
#   just compare      # validate against OpenAL-soft's loopback renderer
#   just clean

CXX      := "clang++"
CXXFLAGS := "-std=c++20 -O2 -Wall -Wextra -I."
AR       := "ar"

LIB      := "libgghrtf.a"
EXAMPLE  := "build/example"
CONVERT  := "build/mhr2ghrft"
DEFAULT  := "openal-soft/hrtf/Default HRTF.mhr"
GHRFT    := "build/Default HRTF.ghrft"

default: build

# Build the static library.
build:
    @mkdir -p build
    {{CXX}} {{CXXFLAGS}} -c gghrtf.cpp -o build/gghrtf.o
    {{AR}} rcs {{LIB}} build/gghrtf.o

# Build the .mhr -> .ghrft converter.
converter: build
    {{CXX}} {{CXXFLAGS}} tools/mhr2ghrft.cpp -o {{CONVERT}}

# Build the example program and link it against the library.
example: build
    {{CXX}} {{CXXFLAGS}} examples/example.cpp -L. -lgghrtf -o {{EXAMPLE}}

# Convert the default data set, build, and run the example on the result.
test: converter example
    ./{{CONVERT}} "{{DEFAULT}}" "{{GHRFT}}"
    ./{{EXAMPLE}} "{{GHRFT}}" build/out.wav

# Validate against OpenAL-soft's loopback renderer (needs openal-soft built).
compare: converter example
    {{CXX}} {{CXXFLAGS}} -Iopenal-soft/include tools/compare.cpp -L. -lgghrtf \
        -Lopenal-soft/build -lopenal -Wl,-rpath,openal-soft/build -o build/compare
    ./build/compare "{{GHRFT}}"

clean:
    rm -rf build {{LIB}}