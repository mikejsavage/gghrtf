/* mhr2ghrft: converts an OpenAL-soft .mhr (v3) HRTF data set into the GHRTF
 * format used by gghrtf. The output is a header + 16-aligned sections that are
 * a direct image of the in-memory arrays.
 *
 * Usage: mhr2ghrft input.mhr output.ghrft
 */

#include "gghrtf.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <span>
#include <vector>

using namespace gghrtf;

namespace {

constexpr std::size_t HeaderMarkerSize = 8;
constexpr unsigned MIN_IR_LENGTH = 8u;

[[noreturn]] void PrematureEOF()
{
    std::fprintf(stderr, "premature end of file\n");
    std::exit(1);
}

std::uint32_t readle(std::span<std::uint8_t> &data, std::size_t bytes)
{
    if(data.size() < bytes)
        PrematureEOF();
    std::uint32_t v = 0;
    for(std::size_t i = 0;i < bytes;i++)
        v |= std::uint32_t{data[i]} << (8*i);
    data = data.subspan(bytes);
    return v;
}

float read24(std::span<std::uint8_t> &data)
{
    if(data.size() < 3)
        PrematureEOF();
    std::int32_t v = data[0] | (data[1]<<8) | (data[2]<<16);
    if(v & 0x800000)
        v |= ~0xffffff;
    data = data.subspan(3);
    return float(v) / 8388608.0f;
}

std::size_t align16(std::size_t v) { return (v + 15) / 16 * 16; }

} /* namespace */

int main(int argc, char **argv)
{
    if(argc != 3)
    {
        std::fprintf(stderr, "usage: %s input.mhr output.ghrft\n", argv[0]);
        return 2;
    }

    std::ifstream file = std::ifstream{argv[1], std::ios::binary};
    if(!file)
    {
        std::perror(argv[1]);
        return 1;
    }
    std::vector<std::uint8_t> data = std::vector<std::uint8_t>{std::istreambuf_iterator<char>{file}, {}};
    std::span<std::uint8_t> view = std::span{data};

    if(view.size() < HeaderMarkerSize
        || std::memcmp(view.data(), "MinPHR03", HeaderMarkerSize) != 0)
    {
        std::fprintf(stderr, "%s: not a v3 .mhr file\n", argv[1]);
        return 1;
    }
    view = view.subspan(HeaderMarkerSize);

    const std::uint32_t rate = readle(view, 4);
    const std::uint32_t channelType = readle(view, 1);
    const std::uint32_t irSize = readle(view, 1);
    const std::uint32_t fdCount = readle(view, 1);
    if(channelType > 1 || irSize < MIN_IR_LENGTH || irSize > HRIR_LENGTH)
    {
        std::fprintf(stderr, "%s: unsupported v3 header\n", argv[1]);
        return 1;
    }

    std::vector<HrtfData::Field> fields = std::vector<HrtfData::Field>(fdCount);
    std::vector<HrtfData::Elevation> elevs = {};
    for(std::size_t f = 0;f < fields.size();f++)
    {
        fields[f].distance = float(readle(view, 2)) / 1000.0f;
        fields[f].ev_count = readle(view, 1);
        const std::size_t ebase = elevs.size();
        elevs.resize(ebase + fields[f].ev_count);
        for(std::size_t i = ebase;i < elevs.size();i++)
            elevs[i].az_count = readle(view, 1);
    }

    elevs[0].ir_offset = 0;
    for(std::size_t i = 1;i < elevs.size();i++)
        elevs[i].ir_offset = elevs[i-1].ir_offset + elevs[i-1].az_count;
    const std::size_t irTotal = std::size_t{elevs.back().ir_offset} + elevs.back().az_count;

    std::vector<HrirArray> coeffs = std::vector<HrirArray>(irTotal);
    std::vector<std::array<std::uint8_t,2>> delays = std::vector<std::array<std::uint8_t,2>>(irTotal);
    /* The file stores all coefficients first, then all delays. */
    for(std::size_t i = 0;i < irTotal;i++)
    {
        for(std::size_t j = 0;j < irSize;j++)
        {
            coeffs[i][j][0] = read24(view);
            if(channelType == 1)
                coeffs[i][j][1] = read24(view);
        }
    }
    for(std::size_t i = 0;i < irTotal;i++)
    {
        delays[i][0] = readle(view, 1);
        if(channelType == 1)
            delays[i][1] = readle(view, 1);
    }

    if(channelType == 0)
    {
        for(std::size_t e = 0;e < elevs.size();e++)
        {
            const std::size_t off = std::size_t{elevs[e].ir_offset};
            const std::size_t az = std::size_t{elevs[e].az_count};
            for(std::size_t j = 0;j < az;j++)
            {
                const std::size_t l = off + j;
                const std::size_t r = off + ((az-j) % az);
                for(std::size_t k = 0;k < irSize;k++)
                    coeffs[r][k][1] = coeffs[l][k][0];
                delays[r][1] = delays[l][0];
            }
        }
    }

    /* v3 is already farthest-first, which is what getCoeffs expects. */

    /* Lay out the file: header, then each section 16-aligned. */
    std::size_t offset = align16(sizeof(Header));
    const std::size_t fieldsOff = offset;  offset = align16(offset + fields.size()*sizeof(HrtfData::Field));
    const std::size_t elevsOff  = offset;  offset = align16(offset + elevs.size()*sizeof(HrtfData::Elevation));
    const std::size_t coeffsOff = offset;  offset = align16(offset + coeffs.size()*sizeof(HrirArray));
    const std::size_t delaysOff = offset;  offset = align16(offset + delays.size()*sizeof(std::array<std::uint8_t,2>));

    std::vector<std::uint8_t> out = std::vector<std::uint8_t>(offset);
    Header *hdr = reinterpret_cast<Header*>(out.data());
    std::memcpy(hdr->magic, "GHRTF01\0", 8);
    hdr->version = 1;
    hdr->sample_rate = rate;
    hdr->ir_size = irSize;
    hdr->field_count = fdCount;
    hdr->sections[SECTION_FIELDS] = {std::uint32_t(fieldsOff), std::uint32_t(fields.size()*sizeof(HrtfData::Field))};
    hdr->sections[SECTION_ELEVS]  = {std::uint32_t(elevsOff),  std::uint32_t(elevs.size()*sizeof(HrtfData::Elevation))};
    hdr->sections[SECTION_COEFFS] = {std::uint32_t(coeffsOff), std::uint32_t(coeffs.size()*sizeof(HrirArray))};
    hdr->sections[SECTION_DELAYS] = {std::uint32_t(delaysOff), std::uint32_t(delays.size()*sizeof(std::array<std::uint8_t,2>))};

    std::memcpy(out.data()+fieldsOff, fields.data(), fields.size()*sizeof(HrtfData::Field));
    std::memcpy(out.data()+elevsOff,  elevs.data(),  elevs.size()*sizeof(HrtfData::Elevation));
    std::memcpy(out.data()+coeffsOff, coeffs.data(), coeffs.size()*sizeof(HrirArray));
    std::memcpy(out.data()+delaysOff, delays.data(), delays.size()*sizeof(std::array<std::uint8_t,2>));

    std::ofstream of = std::ofstream{argv[2], std::ios::binary};
    if(!of)
    {
        std::perror(argv[2]);
        return 1;
    }
    of.write(reinterpret_cast<char*>(out.data()), out.size());
    std::printf("wrote %s (%zu bytes, %zu IRs, irSize=%u, %uhz)\n", argv[2], out.size(), irTotal,
        unsigned(irSize), unsigned(rate));
    return 0;
}