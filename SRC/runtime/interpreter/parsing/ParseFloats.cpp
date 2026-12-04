//
// TODO: add OPS_GetDoubleListInput here
//
#include <vector> 
#include <string>

#include <cstring>
#if defined(_MSC_VER) && !defined(strcasecmp)
#  include <string.h>
#  define strcasecmp _stricmp
#else
#  include <strings.h>
#endif

#include <tcl.h>

namespace Xara {

bool
ArgMatch(const char* const s1, const char* const s2)
{
  return std::strcmp(s1, s2) == 0;
}


bool
ArgMatch(Tcl_Obj* o1, const char* const s2)
{
  return std::strcmp(Tcl_GetString(o1), s2) == 0;
}

int
ReadFloat(Tcl_Interp* interp, const char* const arg, double* val)
{
  return Tcl_GetDouble(interp, arg, val);
}

int
ReadFloat(Tcl_Interp* interp, Tcl_Obj* obj, double* val)
{
  return Tcl_GetDoubleFromObj(interp, obj, val);
}


}

bool
string_to_double(const std::string& text, double& num) 
{
  num = 0.0;
  try {
    num = std::stod(text);
    return true;
  }
  catch (...) {
    return false;
  }
}


// Adapted from ASDEA's string_to_list_of_doubles
bool 
SplitFloatList(const std::string& text, char sep, std::vector<double>& out) 
{
  if (out.size() > 0)
    out.clear();

  std::size_t start = 0, end = 0;

  double value;
  while (true) {
    end = text.find(sep, start);
    if (end == std::string::npos) {
      if (start < text.size()) {
        if (!string_to_double(text.substr(start), value))
          return false;
        out.push_back(value);
      }
      break;
    }
    std::string subs = text.substr(start, end - start);
    if (subs.size() > 0) {
      if (!string_to_double(subs, value))
        return false;
      out.push_back(value);
    }
    start = end + 1;
  }
  return true;
}
