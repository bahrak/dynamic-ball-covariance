#pragma once
#include <fstream>
#include <sstream>
#include <string>

namespace bcov {
inline double proc_status_mib(const char* key){
    std::ifstream f("/proc/self/status");
    std::string line;
    while(std::getline(f,line)){
        if(line.rfind(key,0)==0){
            std::istringstream is(line.substr(std::string(key).size()));
            double kb=0; std::string unit; is>>kb>>unit; return kb/1024.0;
        }
    }
    return -1.0;
}
inline double current_rss_mib_proc(){ return proc_status_mib("VmRSS:"); }
inline double peak_rss_mib_proc(){ return proc_status_mib("VmHWM:"); }
}
