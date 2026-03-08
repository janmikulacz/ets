/**
 * File:    log.h
 *
 * Date:    05.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 * Usage:
 *  using namespace mlp;
 *  InitLogging(log::debug);
 *  LOG_TRC << Color(kRed) << "Hello world!" << kReset;
 *  LOG_DBG << BgColor(kGreen) << "Hello world!" << kReset;
 *  LOG_INF << BgColor(kYellow, kBlack) << "Hello world!" << kReset;
 *  LOG_INF << BgColor(kYellow, kBold) << "Hello world!" << kReset;
 *  LOG_WRN << Style(kUnderline) << "Hello world!" << kReset;
 *  LOG_ERR << Style(kUnderline, kGreen) << "Hello world!" << kReset;
 *  LOG_FTL << Style(kUnderline, kBlack, kGreen) << "Hello world!" << kReset;
 *
 */

#ifndef MLP_LOG_H_
#define MLP_LOG_H_

#ifndef BOOST_LOG_DYN_LINK
#define BOOST_LOG_DYN_LINK
#endif

#include <string>

#include <boost/log/trivial.hpp>

#ifndef LOG_TRC
#define LOG_TRC BOOST_LOG_TRIVIAL(trace)
#endif

#ifndef LOG_DBG
#define LOG_DBG BOOST_LOG_TRIVIAL(debug)
#endif

#ifndef LOG_INF
#define LOG_INF BOOST_LOG_TRIVIAL(info)
#endif

#ifndef LOG_WRN
#define LOG_WRN BOOST_LOG_TRIVIAL(warning)
#endif

#ifndef LOG_ERR
#define LOG_ERR BOOST_LOG_TRIVIAL(error)
#endif

#ifndef LOG_FTL
#define LOG_FTL BOOST_LOG_TRIVIAL(fatal)
#endif

#ifndef LOGF_TRC
#define LOGF_TRC(msg) LOG_TRC << milaps::Color(milaps::kBlue) << msg << milaps::kReset
#endif

#ifndef LOGF_DBG
#define LOGF_DBG(msg) LOG_DBG << milaps::Color(milaps::kGreen) << msg << milaps::kReset
#endif

#ifndef LOGF_INF
#define LOGF_INF(msg) LOG_INF << msg << milaps::kReset
#endif

#ifndef LOGF_WRN
#define LOGF_WRN(msg) LOG_WRN << milaps::Color(milaps::kYellow) << msg << milaps::kReset
#endif

#ifndef LOGF_ERR
#define LOGF_ERR(msg) LOG_ERR << milaps::Color(milaps::kRed) << msg << milaps::kReset
#endif

#ifndef LOGF_FTL
#define LOGF_FTL(msg) LOG_FTL << milaps::Style(milaps::kBold, milaps::kRed) << msg << milaps::kReset
#endif

namespace milaps {

namespace logging = boost::log;
namespace log = boost::log::trivial;
namespace keywords = boost::log::keywords;

static constexpr const char *kMlpLibName = "mlp";
static constexpr const char *kReset = "\u001b[0m";
static constexpr const char *kEndL = "\u001b[0m\n";

enum Style : int {
  kBold = 1,
  kUnderline = 4,
  kReversed = 7
};

enum Color : int {
  kBlack = 0,
  kRed = 1,
  kGreen = 2,
  kYellow = 3,
  kBlue = 4,
  kMagenta = 5,
  kCyan = 6,
  kWhite = 7,
};

inline std::string Color(enum Color txt_color) {
  return "\u001b[3" + std::to_string(txt_color) + "m";
}

inline std::string BgColor(enum Color bg_color) {
  return "\u001b[4" + std::to_string(bg_color) + "m";
}

inline std::string BgColor(enum Color bg_color, enum Color txt_color) {
  return "\u001b[4" + std::to_string(bg_color) + ";3" + std::to_string(txt_color) + "m";
}

inline std::string BgColor(enum Color bg_color, enum Style style) {
  return "\u001b[4" + std::to_string(bg_color) + ";" + std::to_string(style) + "m";
}

inline std::string Style(enum Style style) {
  return "\u001b[" + std::to_string(style) + "m";
}

inline std::string Style(enum Style style, enum Color txt_color) {
  return "\u001b[" + std::to_string(style) + ";3" + std::to_string(txt_color) + "m";
}

inline std::string Style(enum Style style, enum Color txt_color, enum Color bg_color) {
  return "\u001b[" + std::to_string(style) + ";3" + std::to_string(txt_color) + ";4" + std::to_string(bg_color) + "m";
}

void InitLogging(const log::severity_level &level);

}

#endif //MLP_LOG_H_
