#pragma once

// Serialize JSON exactly as CoolProp writes its fluid files: Python's
// `json.dumps(obj, indent=2)` (ensure_ascii=True, separators "," and ": ").
//
// nlohmann's dump(2) differs in two ways that matter there
// (CoolProp/fastchebpure#16): its float format is not always the shortest
// round trip (5.3290705182007514e-15 where Python writes
// 5.329070518200751e-15), and it does not escape non-ASCII.  CoolProp's ATcT
// writer tests re-emit fluid files with Python and compare them byte for byte.
//
// Floats follow Python's float.__repr__: the shortest digits that round-trip
// (std::to_chars), in fixed notation unless the decimal exponent is below -4
// or at least 16, then "d.ddde+XX" with a sign and at least two exponent
// digits; a fixed-notation integral value gets ".0".  Non-finite values throw:
// Python would write NaN/Infinity, which is not JSON and has no place in a
// fluid file.

#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <system_error>

#include "nlohmann/json.hpp"

namespace canonical_json {

/// Python's repr() of a double
inline std::string python_float_repr(double x) {
    if (!std::isfinite(x)) {
        throw std::invalid_argument("canonical_json: non-finite number cannot be written as JSON");
    }
    if (x == 0.0) {
        return std::signbit(x) ? "-0.0" : "0.0";
    }
    // Shortest round-trip digits in scientific form: [-]d[.ddd]e(+|-)XX
    char buf[64];
    auto res = std::to_chars(buf, buf + sizeof(buf), x, std::chars_format::scientific);
    if (res.ec != std::errc{}) {
        throw std::runtime_error("canonical_json: to_chars failed");
    }
    std::string s(buf, res.ptr);
    std::string sign;
    if (s[0] == '-') {
        sign = "-";
        s.erase(0, 1);
    }
    const auto epos = s.find('e');
    const std::string mant = s.substr(0, epos);
    const int exp10 = std::stoi(s.substr(epos + 1));
    std::string digits;
    for (char c : mant) {
        if (c != '.') { digits.push_back(c); }
    }
    const int ndigits = static_cast<int>(digits.size());
    const int decpt = exp10 + 1;  // value = 0.d1d2... x 10^decpt

    std::string out = sign;
    if (decpt <= -4 || decpt > 16) {
        out += digits[0];
        if (ndigits > 1) {
            out += '.';
            out += digits.substr(1);
        }
        char ebuf[8];
        std::snprintf(ebuf, sizeof(ebuf), "e%+03d", exp10);
        out += ebuf;
    } else if (decpt <= 0) {
        out += "0.";
        out += std::string(static_cast<std::size_t>(-decpt), '0');
        out += digits;
    } else if (decpt < ndigits) {
        out += digits.substr(0, static_cast<std::size_t>(decpt));
        out += '.';
        out += digits.substr(static_cast<std::size_t>(decpt));
    } else {
        out += digits;
        out += std::string(static_cast<std::size_t>(decpt - ndigits), '0');
        out += ".0";
    }
    return out;
}

/// Python's json string encoding with ensure_ascii=True.  Input is UTF-8.
inline std::string python_json_string(const std::string& s) {
    std::string out = "\"";
    auto u4 = [&out](unsigned cp) {
        char b[8];
        std::snprintf(b, sizeof(b), "\\u%04x", cp);
        out += b;
    };
    for (std::size_t i = 0; i < s.size();) {
        const auto c = static_cast<unsigned char>(s[i]);
        unsigned cp = 0;
        std::size_t len = 1;
        if (c < 0x80) {
            cp = c;
        } else if ((c >> 5) == 0x6) {
            cp = c & 0x1Fu; len = 2;
        } else if ((c >> 4) == 0xE) {
            cp = c & 0x0Fu; len = 3;
        } else if ((c >> 3) == 0x1E) {
            cp = c & 0x07u; len = 4;
        } else {
            throw std::invalid_argument("canonical_json: invalid UTF-8 lead byte");
        }
        if (i + len > s.size()) {
            throw std::invalid_argument("canonical_json: truncated UTF-8 sequence");
        }
        for (std::size_t k = 1; k < len; ++k) {
            const auto cc = static_cast<unsigned char>(s[i + k]);
            if ((cc >> 6) != 0x2) {
                throw std::invalid_argument("canonical_json: invalid UTF-8 continuation byte");
            }
            cp = (cp << 6) | (cc & 0x3Fu);
        }
        // Strict UTF-8, as nlohmann's own dump() is: reject overlong forms, encoded
        // UTF-16 surrogates and code points past U+10FFFF instead of writing garbage
        static const unsigned min_cp[5] = {0, 0, 0x80, 0x800, 0x10000};
        if (cp < min_cp[len] || (cp >= 0xD800 && cp <= 0xDFFF) || cp > 0x10FFFF) {
            throw std::invalid_argument("canonical_json: invalid UTF-8 (overlong, surrogate or out of range)");
        }
        i += len;
        switch (cp) {
            case '"': out += "\\\""; continue;
            case '\\': out += "\\\\"; continue;
            case '\n': out += "\\n"; continue;
            case '\r': out += "\\r"; continue;
            case '\t': out += "\\t"; continue;
            case '\b': out += "\\b"; continue;
            case '\f': out += "\\f"; continue;
            default: break;
        }
        if (cp >= 0x20 && cp <= 0x7E) {
            out += static_cast<char>(cp);
        } else if (cp < 0x10000) {
            u4(cp);
        } else {  // UTF-16 surrogate pair, as Python writes it
            const unsigned v = cp - 0x10000;
            u4(0xD800 | (v >> 10));
            u4(0xDC00 | (v & 0x3FF));
        }
    }
    out += '"';
    return out;
}

namespace detail {
template <typename Json>
void dump(const Json& j, int indent, int level, std::string& out) {
    const std::string pad_in(static_cast<std::size_t>(indent * (level + 1)), ' ');
    const std::string pad_out(static_cast<std::size_t>(indent * level), ' ');
    switch (j.type()) {
        case nlohmann::json::value_t::object: {
            if (j.empty()) { out += "{}"; return; }
            out += "{\n";
            bool first = true;
            for (auto it = j.begin(); it != j.end(); ++it) {
                if (!first) { out += ",\n"; }
                first = false;
                out += pad_in;
                out += python_json_string(it.key());
                out += ": ";
                dump(it.value(), indent, level + 1, out);
            }
            out += "\n" + pad_out + "}";
            return;
        }
        case nlohmann::json::value_t::array: {
            if (j.empty()) { out += "[]"; return; }
            out += "[\n";
            bool first = true;
            for (const auto& el : j) {
                if (!first) { out += ",\n"; }
                first = false;
                out += pad_in;
                dump(el, indent, level + 1, out);
            }
            out += "\n" + pad_out + "]";
            return;
        }
        case nlohmann::json::value_t::string: out += python_json_string(j.template get_ref<const std::string&>()); return;
        case nlohmann::json::value_t::boolean: out += j.template get<bool>() ? "true" : "false"; return;
        case nlohmann::json::value_t::null: out += "null"; return;
        case nlohmann::json::value_t::number_integer: out += std::to_string(j.template get<std::int64_t>()); return;
        case nlohmann::json::value_t::number_unsigned: out += std::to_string(j.template get<std::uint64_t>()); return;
        case nlohmann::json::value_t::number_float: out += python_float_repr(j.template get<double>()); return;
        default: throw std::invalid_argument("canonical_json: unsupported JSON value type");
    }
}
}  // namespace detail

/// `json.dumps(j, indent=indent)` as Python writes it, without a trailing newline.
/// Key order is the container's order, so pass an ordered_json to keep a file's.
template <typename Json>
std::string dumps(const Json& j, int indent = 2) {
    std::string out;
    detail::dump(j, indent, 0, out);
    return out;
}

}  // namespace canonical_json
