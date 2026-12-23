#ifndef FLUME_TEXT_H_
#define FLUME_TEXT_H_

#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstddef>
#include <cstdlib>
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

//! The whole token as a finite decimal double, or false. A hexadecimal
//! number (0x10) is not one.
inline bool
to_double (const std::string& t, double& v)
{
    if (t.empty() || t.find_first_of("xX") != std::string::npos) { return false; }
    errno = 0;
    char* end = nullptr;
    v = std::strtod(t.c_str(), &end);
    return end == t.c_str() + t.size() && errno != ERANGE && std::isfinite(v);
}

//! A token as a message shows it: in quotes, and cut after 40 characters
//! with its length when it is longer.
inline std::string
shown (const std::string& t)
{
    constexpr std::size_t max_shown = 40;
    if (t.size() <= max_shown) { return "\"" + t + "\""; }
    return "\"" + t.substr(0, max_shown) + "...\" (" + std::to_string(t.size()) + " characters)";
}

} // namespace flume

#endif
