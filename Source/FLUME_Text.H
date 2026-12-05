#ifndef FLUME_TEXT_H_
#define FLUME_TEXT_H_

#include <cctype>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>

namespace flume {

//! A real as text with every digit of its type, so that a value just
//! outside a limit does not print as the limit.
template <typename T>
std::string
all_digits (T v)
{
    std::ostringstream s;
    s << std::setprecision(std::numeric_limits<T>::max_digits10) << v;
    return s.str();
}

//! Whether `s` ends in `tail`.
inline bool
ends_with (const std::string& s, const std::string& tail)
{
    return s.size() >= tail.size() && s.compare(s.size() - tail.size(), tail.size(), tail) == 0;
}

//! `s` in lower case (ASCII letters only).
inline std::string
lower (std::string s)
{
    for (auto& c : s) { c = static_cast<char>(std::tolower(static_cast<unsigned char>(c))); }
    return s;
}

} // namespace flume

#endif
