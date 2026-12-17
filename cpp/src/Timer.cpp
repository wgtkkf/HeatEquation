#include "../include/Timer.hpp"
#include <chrono>
#include <format>
#include <iostream>
#include <utility>

// constructor
Timer::Timer(std::string name)
  : config_name{std::move(name)}{
    // The variables are already set before this bracket opens.
  }

// display function
void Timer::configurationTimer() const{
    std::cout << std::format("Configuration: {}\n", config_name);
}

double Timer::timeCount(const std::function<void()>& func){
    const auto start = std::chrono::steady_clock::now();
    func();
    const auto end = std::chrono::steady_clock::now();
    return std::chrono::duration<double>(end - start).count();
}

void Timer::timeDisplay(double time) const{
  std::cout << std::format("Calculation time: {:.6f} s\n", time);  
}