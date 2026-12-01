#include <exception>
#include <iostream>
#include <string_view>

#include <pilots/app/Runner.hpp>
#include <pilots/config/IniConfig.hpp>
#include <pilots/measures/MeasureRegistry.hpp>

#if PILOTS_HAS_OPENMP && !defined(_OPENMP)
#error "PILOTS advertises OpenMP without exporting the matching compile options"
#endif

int main(int argc, char** argv) {
  if (argc != 2) return 2;
  try {
    if (std::string_view(argv[1]) == "--openmp") {
      std::cout << PILOTS_HAS_OPENMP << '\n';
      return 0;
    }
    if (std::string_view(argv[1]) == "--list-measures") {
      for (const auto& name : pilots::MeasureRegistry::instance().registered_types()) {
        std::cout << name << '\n';
      }
      return 0;
    }

    pilots::IniConfig config(argv[1]);
    pilots::Runner runner(config);
    return runner.run();
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
