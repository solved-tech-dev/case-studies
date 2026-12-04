#ifndef OCP_FIM_CHECKPOINT_IO_HPP
#define OCP_FIM_CHECKPOINT_IO_HPP

#include "UtilError.hpp"

#include <cstdint>
#include <fstream>
#include <type_traits>
#include <vector>

class FimCheckpointIO
{
public:
    FimCheckpointIO(std::fstream& stream, bool loading)
        : stream(stream), loading(loading) {}

    template<typename... Fields>
    void operator()(Fields&... fields)
    {
        const int unused[] = {0, (Field(fields), 0)...};
        (void) unused;
    }

private:
    void Bytes(void* data, std::size_t bytes)
    {
        if (bytes == 0) return;
        if (loading) stream.read(static_cast<char*>(data), bytes);
        else stream.write(static_cast<const char*>(data), bytes);
        if (!stream) OCP_ABORT("FIM checkpoint transfer failed");
    }

    template<typename T>
    void Field(T& value)
    {
        static_assert(std::is_trivially_copyable<T>::value, "checkpoint field");
        Bytes(&value, sizeof(value));
    }

    template<typename T>
    void Field(std::vector<T>& values)
    {
        static_assert(std::is_trivially_copyable<T>::value, "checkpoint vector");
        std::uint64_t count = values.size();
        Field(count);
        if (count != values.size()) OCP_ABORT("FIM checkpoint array size differs from the case");
        Bytes(values.data(), values.size() * sizeof(T));
    }

    std::fstream& stream;
    bool loading;
};

#endif
