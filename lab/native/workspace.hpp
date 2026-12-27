#pragma once

#include <cstdlib>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <string_view>

namespace math_ai {

// Resolve a default output under the active run, project manual run, or cwd.
inline std::string default_output(std::string_view relative_name) {
    namespace fs = std::filesystem;

    const fs::path relative{relative_name};
    if (relative.empty() || relative.is_absolute() || relative.has_root_name()
        || relative.has_root_directory()) {
        throw std::invalid_argument("default output must be a relative path");
    }
    for (const auto& part : relative) {
        if (part == "." || part == "..") {
            throw std::invalid_argument("default output cannot traverse directories");
        }
    }
    if (!relative.has_parent_path()) {
        throw std::invalid_argument("default output must include an area directory");
    }

    const char* run_env = std::getenv("MATH_AI_RUN_DIR");
    const char* project_env = std::getenv("MATH_AI_PROJECT_ROOT");
    fs::path base;
    if (run_env != nullptr && *run_env != '\0') {
        base = fs::path(run_env);
    } else if (project_env != nullptr && *project_env != '\0') {
        base = fs::path(project_env) / "runs" / "manual";
    } else {
        base = fs::current_path() / "runs" / "manual";
    }

    const fs::path output = base / relative;
    fs::create_directories(output.parent_path());
    return output.string();
}

}  // namespace math_ai
