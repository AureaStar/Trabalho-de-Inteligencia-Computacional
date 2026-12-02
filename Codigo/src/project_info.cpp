#include "project_info.hpp"

namespace gtoc_opt {

std::string project_banner() {
    std::string banner;
    banner.reserve(64);
    banner.append(kProjectName);
    banner.append(" v");
    banner.append(kProjectVersion);
    banner.append(" - Multi-Flyby Trajectory Optimizer");
    return banner;
}

}  // namespace gtoc_opt
