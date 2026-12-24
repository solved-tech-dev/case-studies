#include "simulation.h"

int main(int argc, char** argv) try {
    if (argc != 3) {
        std::cerr << "Usage: chrono_pangulu shell|wheel|crank output.bin\n";
        return 2;
    }
    std::cout << std::setprecision(14) << std::unitbuf;
    std::string name = argv[1];
    Run run{argv[2], name != "shell"};
    if (std::filesystem::exists(run.output))
        throw std::runtime_error("Choose a new output file");
    if (name == "shell")
        shell(run);
    else if (name == "wheel")
        wheel(run);
    else if (name == "crank")
        crank(run);
    else
        throw std::invalid_argument("Unknown case: " + name);
    std::cout << "PASS" << std::endl;
    return 0;
} catch (const std::exception& error) {
    std::cerr << "FAIL " << error.what() << std::endl;
    return 1;
}
