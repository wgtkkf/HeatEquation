#pragma once
#include <string>
#include <functional>

class Timer{
  public:
      std::string config_name{""};  
      // constructor
      explicit Timer(std::string name);        
      
      void configurationTimer() const;
      [[nodiscard]] double timeCount(const std::function<void()>& func);
      void timeDisplay(double time) const;
};