/**
 * File:    log.cc
 *
 * Date:    23.09.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "milaps/log.h"

#include <boost/log/core.hpp>
#include <boost/log/expressions.hpp>
#include <boost/log/utility/setup/common_attributes.hpp>
#include <boost/log/utility/setup/console.hpp>

void milaps::InitLogging(const log::severity_level &level) {
  logging::add_common_attributes();
  logging::register_simple_formatter_factory<log::severity_level, char>("Severity");
  logging::add_console_log(std::cout, keywords::format
      = "[%TimeStamp%] [" + std::string(kMlpLibName) + "] [%Severity%] >> %Message%");
  logging::core::get()->set_filter(log::severity >= log::trace);
  logging::core::get()->set_filter(log::severity >= level);
}

