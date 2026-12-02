#ifndef GTOC_OPT_PROJECT_INFO_HPP
#define GTOC_OPT_PROJECT_INFO_HPP

#include <string>
#include <string_view>

namespace gtoc_opt {

inline constexpr std::string_view kProjectName = "gtoc_traj_opt";
inline constexpr std::string_view kProjectVersion = "0.1.0";

/// Retorna o banner textual de identificacao do projeto para CLI e diagnosticos.
std::string project_banner();

}  // namespace gtoc_opt

#endif  // GTOC_OPT_PROJECT_INFO_HPP
