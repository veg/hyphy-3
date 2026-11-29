// Lightweight standalone entry point forwarding to a run_*() symbol in libhyphy3_apps.

#include "hyphy/core/console.hpp"

#include <exception>
#include <iostream>

extern int HYPHY3_STANDALONE_ENTRY(int argc, char* argv[]);

int main(int argc, char* argv[]) {
    try {
        return HYPHY3_STANDALONE_ENTRY(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << hyphy::core::Console::danger("Error: ") << e.what() << "\n";
        return 1;
    }
}
