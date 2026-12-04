#ifndef OCP_SOLVER_TIMING_HPP
#define OCP_SOLVER_TIMING_HPP
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
namespace ocp_timing {
using Clock = std::chrono::steady_clock;
inline Clock::time_point& Origin() { static auto t = Clock::now(); return t; }
inline bool Enabled() { const char* s = std::getenv("OCP_SOLVER_TIMING"); return s && std::string(s)=="1"; }
inline double Seconds(const Clock::time_point& t) { return std::chrono::duration<double>(Clock::now()-t).count(); }
inline void Mark(const char* name, double duration = -1.0) {
    if (!Enabled()) return;
    const double elapsed = Seconds(Origin());
    std::ifstream proc("/proc/self/status"); std::string line; long rss=0, peak=0;
    while (std::getline(proc,line)) {
        if (line.compare(0,6,"VmRSS:")==0) rss=std::stol(line.substr(6));
        if (line.compare(0,6,"VmHWM:")==0) peak=std::stol(line.substr(6));
    }
    std::ostringstream out; out<<std::scientific<<std::setprecision(12)
      <<"[OCP_STAGE] name="<<name<<" since_start_s="<<elapsed
      <<" duration_s="<<duration<<" rss_kib="<<rss<<" peak_rss_kib="<<peak;
    std::cout<<out.str()<<std::endl;
}
inline void Start() { Origin()=Clock::now(); Mark("program_start"); }
}
#endif
