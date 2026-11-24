//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// Provides:
// - ArgSize, StrList, ObjList
// - Helpers: GetDoubleParam, ReadNodeList
//
#pragma once
#include <array>
#include <string.h>
#include <logging/Logging.h>
#ifndef TCL_Char
  typedef const char TCL_Char;
#endif
#ifndef G3_Char
  typedef const char G3_Char;
#endif
typedef const char ** const CharArgs;

// As suggested by https://core.tcl-lang.org/tcl/wiki?name=Migrating+C+extensions+to+Tcl+9
#ifndef TCL_SIZE_MAX
typedef int Tcl_Size;
#define TCL_SIZE_MAX INT_MAX
#endif

#include "ArgSize.h"

// #define OPS_API
#if defined(OPS_API)
# if !defined(_TCL)
  struct Tcl_Interp {};
  typedef const char Tcl_Obj;
  typedef void* ClientData;
  enum {
    TCL_OK    = 0,
    TCL_ERROR = 1
  };
  extern "C" {
  typedef int (Tcl_CmdProc)(ClientData, Tcl_Interp *, Tcl_Size, const TCL_Char *const []);
  int Tcl_GetDouble(Tcl_Interp *interp, const char *arg, double *value);
  int Tcl_GetInt(Tcl_Interp *interp, const char *arg, int *value);
  int Tcl_Free(char *ptr);
  int Tcl_SplitList(Tcl_Interp *interp, const char *list, int *argcPtr, TCL_Char ***argvPtr);
  char* Tcl_GetString(const char *arg);


  void* Tcl_GetAssocData(Tcl_Interp *interp, const char *name, void *deleteProc);
  int Tcl_SetAssocData(Tcl_Interp *interp, const char *name, void *deleteProc, void *clientData);
  int Tcl_Eval(Tcl_Interp *interp, const char *script);
  }
# endif

  namespace OpenSees {
  template<Tcl_CmdProc *Proc>
  int InvokeTclCommand(void* context) {
    Tcl_Size argc = 0;
    TCL_Char **argv = nullptr;
    Tcl_Interp interp {};
    return Proc(context, &interp, argc, argv);
  }
  } // namespace OpenSees
#else
# include "InputAPI.h"
# include <tcl.h>
#endif

class Parameter;
class Domain;

namespace OpenSees {
namespace Parsing {
int
GetDoubleParam(Tcl_Interp*, Domain&, const char* arg, double* value, Parameter*&);

} // namespace Parsing

} // namespace OpenSees



namespace Xara {

bool ArgMatch(const char* const s1, const char* const s2);
bool ArgMatch(Tcl_Obj* o1, const char* const s2);
int  ReadFloat(Tcl_Interp* interp, const char* const arg, double* val);
int  ReadFloat(Tcl_Interp* interp, Tcl_Obj* obj, double* val);

template <int nen>
static inline int 
ReadNodeList(Tcl_Interp* interp, 
            ArgSize argc, 
            TCL_Char** const argv, 
            std::array<int, nen> &tags,
            int &n_parsed,
            int &argi
          ) noexcept
{
  // argv is one of:
  //  element Name tag node1 node2 ...
  //  element Name tag [list of nodes]
  //
  // Succeed even if fewer than nen nodes are provided
  //
  const int target = n_parsed;
  // a violation here is a programming error; dont report to user
  // assert(target <= nen);
  if (target > nen)
    return TCL_ERROR;

  n_parsed = -1;

  if (argi >= argc) {
    opserr << OpenSees::PromptValueError << "insufficient arguments\n";
    return TCL_ERROR;
  }

  // 
  if (Tcl_GetInt(interp, argv[argi], &tags[0]) == TCL_OK) {
    if (target <= 0) {
      opserr << "Indeterminate node count" << OpenSees::SignalMessageEnd;
      return TCL_ERROR;
    }
    n_parsed = 1;
    for (int i = 1; i < target; ++i) {
      if (i + argi >= argc) {
        opserr << "Missing node tags, expected " << target << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }

      if (Tcl_GetInt(interp, argv[argi+i], &tags[i]) != TCL_OK) {
        opserr << "Invalid node tag " << argv[argi+i] << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      n_parsed += 1;
    }
    argi += n_parsed;
    return TCL_OK;
  } 
  else {
    ArgSize list_argc;
    TCL_Char **list_argv;
    if (Tcl_SplitList(interp, argv[argi], &list_argc, &list_argv) != TCL_OK) {
      opserr << OpenSees::PromptValueError << "expected list of nodes\n";
      return TCL_ERROR;
    }
    if (list_argc > nen) {
      opserr << OpenSees::PromptValueError << "Too many nodes provided, expected at most " << nen 
             << OpenSees::SignalMessageEnd;
      Tcl_Free((char *)list_argv);
      return TCL_ERROR;
    }

    // if (target > 0 && target != list_argc) {
    //   opserr << "Unexpected number of nodes" << OpenSees::SignalMessageEnd;
    //   return TCL_ERROR;
    // }

    n_parsed = 0;
    for (int i = 0; i < list_argc; ++i) {
      if (Tcl_GetInt(interp, list_argv[i], &tags[i]) != TCL_OK) {
        opserr << OpenSees::PromptValueError << "invalid node " << list_argv[i] << "\n";
        Tcl_Free((char *)list_argv);
        return TCL_ERROR;
      }
      n_parsed++;
    }
    Tcl_Free((char *)list_argv);
    argi += 1;
  }

  return TCL_OK;
}


} // namespace Xara



#define XARA_CMD(fn, cd, it, ac, av) \
  int XaraCmd_##fn(ClientData cd, \
                    Tcl_Interp *it, \
                    ArgSize ac, \
                    TCL_Char ** const av)
