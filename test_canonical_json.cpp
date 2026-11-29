// The canonical JSON writer must match Python's json.dumps(indent=2) byte for
// byte (CoolProp/fastchebpure#16).  Every expected string here comes from
// Python, via tests/make_canonical_json_fixtures.py, never from hand.

#include <catch2/catch_test_macros.hpp>

#include <cstdint>
#include <cstring>
#include <limits>
#include <fstream>
#include <sstream>
#include <string>

#include "nlohmann/json.hpp"

#include "canonical_json.hpp"

namespace {
nlohmann::json load_fixtures() {
    std::ifstream ifs(CANONICAL_JSON_FIXTURES);
    REQUIRE(ifs.good());
    std::stringstream ss;
    ss << ifs.rdbuf();
    return nlohmann::json::parse(ss.str());
}
double from_bits(const std::string& hex) {
    const std::uint64_t u = std::stoull(hex, nullptr, 16);
    double d;
    std::memcpy(&d, &u, sizeof d);
    return d;
}
}  // namespace

TEST_CASE("python_float_repr matches Python repr() for every fixture double", "[canonical_json]") {
    const auto fx = load_fixtures();
    const auto& floats = fx.at("floats");
    REQUIRE(floats.size() == 651);  // every fixture double, none dropped
    std::size_t mismatches = 0;
    for (const auto& row : floats) {
        const double x = from_bits(row.at(0).get<std::string>());
        const std::string expected = row.at(1).get<std::string>();
        const std::string got = canonical_json::python_float_repr(x);
        if (got != expected) {
            ++mismatches;
            if (mismatches <= 10) {
                INFO("bits " << row.at(0).get<std::string>() << ": got " << got << ", Python " << expected);
                CHECK(got == expected);
            }
        }
    }
    CHECK(mismatches == 0);
}

TEST_CASE("python_json_string matches Python's ensure_ascii escaping", "[canonical_json]") {
    const auto fx = load_fixtures();
    REQUIRE(fx.at("strings").size() == 15);  // every fixture string, none dropped
    for (const auto& row : fx.at("strings")) {
        const std::string s = row.at(0).get<std::string>();
        CAPTURE(s);
        CHECK(canonical_json::python_json_string(s) == row.at(1).get<std::string>());
    }
}

TEST_CASE("dumps reproduces Python's json.dumps(indent=2) of a composite document", "[canonical_json]") {
    const auto fx = load_fixtures();
    const std::string expected = fx.at("doc_dumps").get<std::string>();
    // Parsing Python's own output and writing it again must give the same text,
    // with key order kept (ordered_json) and ints, floats and -0.0 kept apart
    const auto doc = nlohmann::ordered_json::parse(expected);
    CHECK(canonical_json::dumps(doc) == expected);
}

TEST_CASE("Non-finite numbers and invalid UTF-8 throw", "[canonical_json]") {
    CHECK_THROWS(canonical_json::python_float_repr(std::numeric_limits<double>::quiet_NaN()));
    CHECK_THROWS(canonical_json::python_float_repr(std::numeric_limits<double>::infinity()));
    CHECK_THROWS(canonical_json::python_json_string(std::string("\xff")));
    CHECK_THROWS(canonical_json::python_json_string(std::string("\xc3")));          // truncated
    CHECK_THROWS(canonical_json::python_json_string(std::string("\xc0\x80")));      // overlong NUL
    CHECK_THROWS(canonical_json::python_json_string(std::string("\xe0\x80\xaf")));  // overlong '/'
    CHECK_THROWS(canonical_json::python_json_string(std::string("\xed\xa0\x80")));  // encoded surrogate U+D800
    CHECK_THROWS(canonical_json::python_json_string(std::string("\xf4\x90\x80\x80")));  // U+110000
    CHECK_THROWS(canonical_json::python_json_string(std::string("\xf5\x80\x80\x80")));  // lead byte F5
    // The largest valid code point still encodes, as a surrogate pair
    CHECK(canonical_json::python_json_string(std::string("\xf4\x8f\xbf\xbf")) == "\"\\udbff\\udfff\"");
}
