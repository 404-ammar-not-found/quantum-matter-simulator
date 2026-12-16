#include "hydrogen/dynamics.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>

int main() {
    // Resonant sin² envelope, pi area from the 1s-2p dipole matrix element.
    constexpr double duration=1700;
    double peak=2*std::numbers::pi/(duration*(256/(81*std::sqrt(18.0))));
    struct Run {int cells,channels,box,steps;};
    // Retain the original checks, then vary one numerical input per row.
    for (auto [cells,channels,box,steps] : {
        Run{16,6,100,8000},Run{24,6,100,12000},Run{24,6,100,16000},
        Run{48,6,100,16000},Run{48,6,500,16000},Run{48,8,500,16000}}) {
        auto p=hydrogen::pulse(cells,channels,box,duration,steps,peak);
        std::cout << std::setprecision(15) << cells << " cells, " << channels << " channels, "
                  << box << " bohr, " << steps << " steps: norm=" << p.norm << " 2p=" << p.excited << std::endl;
    }
}
