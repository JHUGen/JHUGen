#include <exception>
#include <iostream>
#include "JHUGenLexiconOptionParser.h"
#include "JHUGenLexiconTranslator.h"
#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>

// From Jeff: format a double with high precision, snapping near-integers
static std::string formatHighPrecision(double value, int precision = 17){
  double rounded = std::round(value);
  if (std::abs(value - rounded) < std::pow(10.0, -(precision - 1))){ // Note from Jeff: Very rare that the input will be set in such a way the couplings will actually need 10^-16 precision on outout and be almost an integer 
    std::ostringstream oss;
    oss << std::setprecision(precision) << rounded; 
    return oss.str();
  }
  std::ostringstream oss;
  oss << std::setprecision(precision) << std::defaultfloat << value;
  return oss.str();
}

int main(int argc, char** argv){
  using namespace std;
  try{
    JHUGenLexiconOptionParser options(argc, argv);
    if (!JHUGenLexiconOptionParser::globalHelpFlag){
      JHUGenLexiconTranslator translator(options);
      bool firstEntry = true;
      for (auto const& it:translator.getParameters()){
        if (!firstEntry) cout << " ";
        cout << it.first << "=" << formatHighPrecision(it.second);
        firstEntry = false;
      }
      for (auto const& it:translator.getCouplings()){
        if (!firstEntry) cout << " ";
        cout << it.first << "="
             << formatHighPrecision(it.second.first) << ","
             << formatHighPrecision(it.second.second);
        firstEntry = false;
      }
      cout << endl;
    }
    return 0;
  }
  catch (const std::exception&){
    return 1;
  }
}
