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

// Description: This file contains basic commands that enhance the
// experience of the interpreter. This file should not reference
// any analysis or modeling classes.
//
// Provides:
// - XaraInit_InterpreterCommands
//
#include <assert.h>
#include <runtimeAPI.h>
#include <G3_Runtime.h>
#include <Logging.h>
#include <Parsing.h>
#include <Timer.h>
#include <cmath>


#include <Parsing.h>

extern Tcl_CmdProc XaraCmd_wipe;
Tcl_CmdProc TclCommand_clearAnalysis;
Tcl_CmdProc XaraCmd_model;
// nodes.cpp
Tcl_CmdProc TclCommand_wipeNodes;
// formats.cpp
Tcl_CmdProc XaraCmd_convertBinaryToText;
Tcl_CmdProc XaraCmd_convertTextToBinary;
Tcl_CmdProc XaraCmd_stripOpenSeesXML;
// domain/peri/commands.cpp
Tcl_CmdProc Tcl_Peri;

static Tcl_CmdProc XaraCmd_defaultUnits;


struct char_cmd {
  const char* name; Tcl_CmdProc*  func;
}
const InterpreterCommands[] =  {
  {"peri",                 Tcl_Peri},

  {"stripXML",             XaraCmd_stripOpenSeesXML    },
  {"convertBinaryToText",  XaraCmd_convertBinaryToText },
  {"convertTextToBinary",  XaraCmd_convertTextToBinary },
};


static Tcl_ObjCmdProc *Tcl_putsCommand = nullptr;
static Timer *theTimer = nullptr;

class ProgressBar;
Tcl_ObjCmdProc TclObjCommand_progress;
extern ProgressBar* progress_bar_ptr;


const char *getInterpPWD(Tcl_Interp *interp);


int TclObjCommand_pragma([[maybe_unused]] ClientData, 
                     Tcl_Interp *, Tcl_Size, Tcl_Obj *const objv[]);


static int
XaraCmd_removed_warning(ClientData clientData, Tcl_Interp *interp, ArgSize argc, TCL_Char **argv)
{
  opserr << "Command '" << argv[0] << "' has been removed and may raise an error in future versions.\n";
  return TCL_OK;
}

//
// Consider reimplmenting to use Tcl built-ins; see
// https://wiki.tcl-lang.org/page/timers
//
static int
startTimer(ClientData clientData, Tcl_Interp *interp, Tcl_Size argc, TCL_Char ** const argv)
{
  if (theTimer == nullptr)
    theTimer = new Timer();

  theTimer->start();
  return TCL_OK;
}

static int
stopTimer(ClientData clientData, Tcl_Interp *interp, Tcl_Size argc, TCL_Char ** const argv)
{
  if (theTimer == nullptr)
    return TCL_OK;

  theTimer->pause();
  opserr << *theTimer;
  return TCL_OK;
}

static int
timer(ClientData clientData, Tcl_Interp* interp, Tcl_Size argc, TCL_Char** const argv)
{
  if ((argc == 1) || (strcmp(argv[1], "start")==0)) {
    stopTimer(clientData, interp, argc, argv);
    return startTimer(clientData, interp, argc, argv);
  } else if (strcmp(argv[1], "stop")==0) {
    return stopTimer(clientData, interp, argc, argv);
  }
  opserr << "Unknown argument '" << argv[1] << "'\n";
  return TCL_ERROR;
}

//
// revised puts command to send to stderr
//
static int
OpenSees_putsCommand(ClientData dummy, Tcl_Interp *interp, Tcl_Size objc,
                     Tcl_Obj *const objv[])
{
  // Tcl_Channel chan;           // The channel to puts on.
  Tcl_Obj *string;            /* String to write. */
  Tcl_Obj *chanObjPtr = NULL; /* channel object. */
  int newline;                /* Add a newline at end? */

  switch (objc) {
  case 2: /* [puts $x] */
    string = objv[1];
    newline = 1;
    break;

  case 3: /* [puts -nonewline $x] or [puts $chan $x] */
    if (strcmp(Tcl_GetString(objv[1]), "-nonewline") == 0) {
      newline = 0;
    } else {
      newline = 1;
      chanObjPtr = objv[1];
    }
    string = objv[2];
    break;

  case 4: /* [puts -nonewline $chan $x] or [puts $chan $x nonewline] */
    newline = 0;
    if (strcmp(Tcl_GetString(objv[1]), "-nonewline") == 0) {
      chanObjPtr = objv[2];
      string = objv[3];
      break;

    } else if (strcmp(Tcl_GetString(objv[3]), "nonewline") == 0) {
      /*
       * The code below provides backwards compatibility with an old
       * form of the command that is no longer recommended or
       * documented. See also [Bug #3151675]. Will be removed in Tcl 9,
       * maybe even earlier.
       */
      chanObjPtr = objv[1];
      string = objv[2];
      break;
    }
    /* Fall through */
  default:
    /* [puts] or [puts some bad number of arguments...] */
    Tcl_WrongNumArgs(interp, 1, objv, "?-nonewline? ?channelId? string");
    return TCL_ERROR;
  }

  if (chanObjPtr == NULL) {
    G3_Runtime *rt;
    if ((rt = G3_getRuntime(interp))) {
      if (newline == 0)
        fprintf(rt->streams[1], "%s", Tcl_GetString(string));
      else
        fprintf(rt->streams[1], "%s\n", Tcl_GetString(string));

    } else {
      if (newline == 0)
        opserr << Tcl_GetString(string);
      else
        opserr << Tcl_GetString(string) << "\n";
    }
    return TCL_OK;
  } else {
    assert(Tcl_putsCommand != nullptr);
    return Tcl_putsCommand(dummy, interp, objc, objv);

    return TCL_OK;
  }
}


static int
OPS_SetObjCmd(ClientData clientData, 
              Tcl_Interp *interp, 
              Tcl_Size objc,
              Tcl_Obj *const objv[])
{

  Tcl_Obj *varValueObj;

  if (objc == 2) {
    varValueObj = Tcl_ObjGetVar2(interp, objv[1], NULL, TCL_LEAVE_ERR_MSG);
    if (varValueObj == NULL) {
      return TCL_ERROR;
    }
    Tcl_SetObjResult(interp, varValueObj);
    return TCL_OK;
  } else if (objc == 3) {
    varValueObj =
        Tcl_ObjSetVar2(interp, objv[1], NULL, objv[2], TCL_LEAVE_ERR_MSG);
    if (varValueObj == NULL) {
      return TCL_ERROR;
    }
    Tcl_SetObjResult(interp, varValueObj);
    return TCL_OK;
  } else {
    Tcl_WrongNumArgs(interp, 1, objv, "varName ?newValue?");
    return TCL_ERROR;
  }

  return 0;
}


static int
logFile(ClientData clientData, Tcl_Interp *interp, Tcl_Size argc, TCL_Char ** const argv)
{
  if (argc < 2) {
    opserr << "WARNING no filename supplied\n";
    return TCL_ERROR;
  }
  bool echo = true;
  openMode mode = openMode::OVERWRITE;

  int cArg = 2;
  while (cArg < argc) {
    if (strcmp(argv[cArg], "-append") == 0)
      mode = openMode::APPEND;

    if (strcmp(argv[cArg], "-noEcho") == 0)
      echo = false;
    cArg++;
  }

  if (opserr.setFile(argv[1], mode, echo) < 0) {
    opserr << "WARNING logFile " << argv[1] << " failed to set the file"
           << "\n";
  }
  std::string cmd = std::string{"namespace eval opensees::internal {set log_file \""}
                  + std::string{argv[1]}
                  + std::string{"\"}\n"};

  Tcl_Eval(interp, cmd.c_str());

  return TCL_OK;
}

static int
setPrecision(ClientData clientData, Tcl_Interp *interp, Tcl_Size argc,
             TCL_Char ** const argv)
{

  if (argc < 2) {
    opserr << "WARNING setPrecision precision? - no precision value supplied\n";
    return TCL_ERROR;
  }
  int precision;
  if (Tcl_GetInt(interp, argv[1], &precision) != TCL_OK) {
    opserr << "WARNING setPrecision precision? - error reading precision value "
              "supplied\n";
    return TCL_ERROR;
  }
  opserr.setPrecision(precision);

  return TCL_OK;
}

const char *
getInterpPWD(Tcl_Interp *interp)
{
  static char *pwd = 0;

  if (pwd != 0)
    delete[] pwd;

  Tcl_DString buf;
  const char *objPWD = Tcl_GetCwd(interp, &buf);

  pwd = new char[strlen(objPWD) + 1];
  strcpy(pwd, objPWD);

  Tcl_DStringFree(&buf);

  return pwd;
}

static int
XaraCmd_source(ClientData dummy,      /* Not used. */
              Tcl_Interp *interp,    /* Current interpreter. */
              int objc,              /* Number of arguments. */
              Tcl_Obj *CONST objv[]) /* Argument objects. */
{
  Tcl_Obj *fileName;

  if (objc != 2 && objc != 4) {
    Tcl_WrongNumArgs(interp, 1, objv, "?-encoding name? fileName");
    return TCL_ERROR;
  }

  fileName = objv[objc - 1];

  if (objc == 4) {
    static CONST char *options[] = {"-encoding", NULL};
    int index;

    if (TCL_ERROR == Tcl_GetIndexFromObj(interp, objv[1], options, "option",
                                         TCL_EXACT, &index)) {
      return TCL_ERROR;
    }
  }

  const char *fileN = Tcl_GetString(fileName);

  return Tcl_EvalFile(interp, fileN);
}

static int
OpenSeesExit(ClientData clientData, Tcl_Interp *interp, Tcl_Size argc,
             TCL_Char ** const argv)
{
  //  theDomain.clearAll();

#ifdef _PARALLEL_PROCESSING
  // mpi clean up
  if (theMachineBroker != 0) {
    theMachineBroker->shutdown();
    fprintf(stderr, "Process Terminating\n");
  }
  MPI_Finalize();
#endif

#ifdef _PARALLEL_INTERPRETERS
  // mpi clean up
  if (theMachineBroker != 0) {
    theMachineBroker->shutdown();
    fprintf(stderr, "Process Terminating\n");
  }
  MPI_Finalize();
#endif

  int returnCode = 0;
  if (argc > 1) {
    if (Tcl_GetInt(interp, argv[1], &returnCode) != TCL_OK)
      opserr << "WARNING: OpenSeesExit - failed to read return code\n";
  }
  Tcl_Exit(returnCode);

  return 0;
}

static int
maxOpenFiles(ClientData clientData, Tcl_Interp *interp, Tcl_Size argc,
             TCL_Char ** const argv)
{
  int maxOpenFiles;

  if (Tcl_GetInt(interp, argv[1], &maxOpenFiles) != TCL_OK) {
    return TCL_ERROR;
  }

#ifdef _WIN32
  int newMax = _setmaxstdio(maxOpenFiles);
  if (maxOpenFiles > 2048) {
    opserr << "setMaxOpenFiles: too many files specified (2048 max)\n";
  } else {
    if (newMax != maxOpenFiles) {
      opserr << "setMaxOpenFiles FAILED: max allowed files: " << newMax;
      return TCL_ERROR;
    }
  }
  return TCL_OK;
#endif

  opserr << "setMaxOpenFiles not available on this machine\n";
  return TCL_OK;
}


int
XaraInit_InterpreterCommands(Tcl_Interp *interp)
{

  // redo puts command so we can capture puts into std:cerr
  Tcl_CmdInfo putsCommandInfo;
  Tcl_GetCommandInfo(interp, "puts", &putsCommandInfo);
  Tcl_putsCommand = putsCommandInfo.objProc;

  // if handle, use our procedure as opposed to theirs
  if (Tcl_putsCommand != nullptr) {
    Tcl_CreateObjCommand(interp, "oldputs", Tcl_putsCommand,      nullptr, nullptr);
    Tcl_CreateObjCommand(interp, "puts",    OpenSees_putsCommand, nullptr, nullptr);
  }


#ifndef _LINUX
  opserr.setFloatField(OPS_Stream::Float::Scientific);
  opserr.setFloatField(OPS_Stream::Float::Fixed);
#endif
  Tcl_Eval(interp, "rename load opensees::import;");
  Tcl_Eval(interp, "interp alias {} import {} opensees::import");


  Tcl_CreateCommand(interp, "logFile",             logFile,      nullptr, nullptr);
  Tcl_CreateCommand(interp, "setPrecision",        setPrecision, nullptr, nullptr);
  Tcl_CreateCommand(interp, "exit",                OpenSeesExit, nullptr, nullptr);
  Tcl_CreateCommand(interp, "quit",                OpenSeesExit, nullptr, nullptr);
  // Tcl_CreateCommand(interp, "fault", 
  //   [](ClientData, Tcl_Interp*, int, G3_Char**)->int{throw 20; return 0;}, nullptr, nullptr);

  Tcl_CreateCommand(interp, "defaultUnits",        XaraCmd_defaultUnits, nullptr, nullptr);

  // Timer
  Tcl_CreateCommand(interp, "start",               startTimer,   nullptr, nullptr);
  Tcl_CreateCommand(interp, "stop",                stopTimer,    nullptr, nullptr);
  Tcl_CreateCommand(interp, "timer",               timer,        nullptr, nullptr);

  // File utilities
  Tcl_CreateCommand(interp, "setMaxOpenFiles",     maxOpenFiles,        nullptr, nullptr);

  // Some entry points
  Tcl_CreateCommand(interp, "model",               XaraCmd_model,   nullptr, nullptr);
  Tcl_CreateCommand(interp, "opensees::model",     XaraCmd_model,   nullptr, nullptr);
  Tcl_CreateCommand(interp, "wipe",                XaraCmd_wipe,      nullptr, nullptr);
  Tcl_CreateCommand(interp, "_wipeNodes",          TclCommand_wipeNodes,      nullptr, nullptr);
  Tcl_CreateCommand(interp, "_clearAnalysis",      TclCommand_clearAnalysis,  nullptr, nullptr);

  

  Tcl_CreateObjCommand(interp, "pset",             OPS_SetObjCmd, nullptr, nullptr);
  Tcl_CreateObjCommand(interp, "source",           XaraCmd_source, nullptr, nullptr);
  Tcl_CreateObjCommand(interp, "pragma",           TclObjCommand_pragma, nullptr, nullptr);
  Tcl_CreateObjCommand(interp, "progress",         TclObjCommand_progress, (ClientData)&progress_bar_ptr, nullptr);

  Tcl_CreateCommand(interp, "vpn",                  XaraCmd_removed_warning, nullptr, nullptr);
  Tcl_CreateCommand(interp, "vup",                  XaraCmd_removed_warning, nullptr, nullptr);
  Tcl_CreateCommand(interp, "vrp",                  XaraCmd_removed_warning, nullptr, nullptr);
  Tcl_CreateCommand(interp, "prp",                  XaraCmd_removed_warning, nullptr, nullptr);
  Tcl_CreateCommand(interp, "viewWindow",           XaraCmd_removed_warning, nullptr, nullptr);
  Tcl_CreateCommand(interp, "display",              XaraCmd_removed_warning, nullptr, nullptr);

  //
  static int ncmd = sizeof(InterpreterCommands)/sizeof(char_cmd);

  for (int i = 0; i < ncmd; i++)
    Tcl_CreateCommand(interp, 
        InterpreterCommands[i].name, 
        InterpreterCommands[i].func, 
        (ClientData) nullptr, nullptr);

  return TCL_OK;
}


static int
XaraCmd_defaultUnits(ClientData clientData, Tcl_Interp *interp, ArgSize argc, TCL_Char **argv)
{
  // defaultUnits -Force type? -Length type? -Time type?
  if (argc < 7) {
    opserr << "defaultUnits - missing a unit type\n";
    return -1;
  }

  const char *force = 0;
  const char *length = 0;
  const char *time = 0;
  const char *temperature = "N/A";

  int count = 1;
  while (count < argc) {
    if ((strcmp(argv[count], "-force") == 0) || (strcmp(argv[count], "-Force") == 0)
        || (strcmp(argv[count], "-FORCE") == 0)) {
        force = argv[count + 1];
    }
    else if ((strcmp(argv[count], "-length") == 0) || (strcmp(argv[count], "-Length") == 0)
        || (strcmp(argv[count], "-LENGTH") == 0)) {
        length = argv[count + 1];
    }
    else if ((strcmp(argv[count], "-time") == 0) || (strcmp(argv[count], "-Time") == 0)
        || (strcmp(argv[count], "-TIME") == 0)) {
        time = argv[count + 1];
    }
    else if ((strcmp(argv[count], "-temperature") == 0) || 
             (strcmp(argv[count], "-Temperature") == 0) || 
             (strcmp(argv[count], "-TEMPERATURE") == 0) || 
             (strcmp(argv[count], "-temp") == 0) || 
             (strcmp(argv[count], "-Temp") == 0) || 
             (strcmp(argv[count], "-TEMP") == 0)) {
        temperature = argv[count + 1];
    }
    else {
      opserr << OpenSees::PromptValueError 
             << "unrecognized unit: " << argv[count] << "\n";
      return -1;
    }
    count += 2;
  }

  if (length == 0 || force == 0 || time == 0) {
    opserr << "defaultUnits - missing a unit type want: defaultUnits -Force type? -Length type? -Time type?\n";
    return -1;
  }

  double lb, kip, n, kn, mn, kgf, tonf;
  double in, ft, mm, cm, m;
  double sec, msec;

  if ((strcmp(force, "lb") == 0) || (strcmp(force, "lbs") == 0)) {
    lb = 1.0;
  }
  else if ((strcmp(force, "kip") == 0) || (strcmp(force, "kips") == 0)) {
    lb = 0.001;
  }
  else if ((strcmp(force, "N") == 0)) {
    lb = 4.4482216152605;
  }
  else if ((strcmp(force, "kN") == 0) || (strcmp(force, "KN") == 0) || (strcmp(force, "kn") == 0)) {
    lb = 0.0044482216152605;
  }
  else if ((strcmp(force, "mN") == 0) || (strcmp(force, "MN") == 0) || (strcmp(force, "mn") == 0)) {
    lb = 0.0000044482216152605;
  }
  else if ((strcmp(force, "kgf") == 0)) {
    lb = 4.4482216152605 / 9.80665;
  }
  else if ((strcmp(force, "tonf") == 0)) {
    lb = 4.4482216152605 / 9.80665 / 1000.0;
  }
  else {
    lb = 1.0;
    opserr << OpenSees::PromptValueError 
           << "unknown force type, valid options: lb, kip, N, kN, MN, kgf, tonf\n";
    return TCL_ERROR;
  }

  if ((strcmp(length, "in") == 0) || (strcmp(length, "inch") == 0)) {
    in = 1.0;
  }
  else if ((strcmp(length, "ft") == 0) || (strcmp(length, "feet") == 0)) {
    in = 1.0 / 12.0;
  }
  else if ((strcmp(length, "mm") == 0)) {
    in = 25.4;
  }
  else if ((strcmp(length, "cm") == 0)) {
    in = 2.54;
  }
  else if ((strcmp(length, "m") == 0)) {
    in = 0.0254;
  }
  else {
    in = 1.0;
    opserr << OpenSees::PromptValueError 
           << "unknown length type, valid options: in, ft, mm, cm, m\n";
    return TCL_ERROR;
  }

  if ((strcmp(time, "sec") == 0) || (strcmp(time, "Sec") == 0)) {
    sec = 1.0;
  }
  else if ((strcmp(time, "msec") == 0) || (strcmp(time, "mSec") == 0)) {
    sec = 1000.0;
  }
  else {
    sec = 1.0;
    opserr << "defaultUnits - unknown time type, valid options: sec, msec\n";
    return TCL_ERROR;
  }

  kip  = lb / 0.001;
  n    = lb / 4.4482216152605;
  kn   = lb / 0.0044482216152605;
  mn   = lb / 0.0000044482216152605;
  kgf  = lb / (4.4482216152605 / 9.80665);
  tonf = lb / (4.4482216152605 / 9.80665 / 1000.0);

  ft = in * 12.0;
  mm = in / 25.4;
  cm = in / 2.54;
  m = in / 0.0254;

  msec = sec * 0.001;

  char string[50];

  sprintf(string, "set lb %.18e", lb);   Tcl_Eval(interp, string);
  sprintf(string, "set lbf %.18e", lb);   Tcl_Eval(interp, string);
  sprintf(string, "set kip %.18e", kip);   Tcl_Eval(interp, string);
  sprintf(string, "set N %.18e", n);   Tcl_Eval(interp, string);
  sprintf(string, "set kN %.18e", kn);   Tcl_Eval(interp, string);
  sprintf(string, "set Newton %.18e", n);   Tcl_Eval(interp, string);
  sprintf(string, "set kNewton %.18e", kn);   Tcl_Eval(interp, string);
  sprintf(string, "set MN %.18e", mn);   Tcl_Eval(interp, string);
  sprintf(string, "set kgf %.18e", kgf);   Tcl_Eval(interp, string);
  sprintf(string, "set tonf %.18e", tonf);   Tcl_Eval(interp, string);

  sprintf(string, "set in %.18e", in);   Tcl_Eval(interp, string);
  sprintf(string, "set inch %.18e", in);   Tcl_Eval(interp, string);
  sprintf(string, "set ft %.18e", ft);   Tcl_Eval(interp, string);
  sprintf(string, "set mm %.18e", mm);   Tcl_Eval(interp, string);
  sprintf(string, "set cm %.18e", cm);   Tcl_Eval(interp, string);
  sprintf(string, "set m  %.18e", m);   Tcl_Eval(interp, string);
  sprintf(string, "set meter  %.18e", m);   Tcl_Eval(interp, string);

  sprintf(string, "set sec %.18e", sec);   Tcl_Eval(interp, string);
  sprintf(string, "set msec %.18e", msec);   Tcl_Eval(interp, string);

  double g = 32.174049*ft / (sec*sec);
  sprintf(string, "set g %.18e", g);   Tcl_Eval(interp, string);
  sprintf(string, "set kg %.18e", n*sec*sec / m);   Tcl_Eval(interp, string);
  sprintf(string, "set Mg %.18e", 1e3*n*sec*sec / m);   Tcl_Eval(interp, string);
  sprintf(string, "set slug %.18e", lb*sec*sec / ft);   Tcl_Eval(interp, string);
  sprintf(string, "set Pa %.18e", n / (m*m));   Tcl_Eval(interp, string);
  sprintf(string, "set kPa %.18e", 1e3*n / (m*m));   Tcl_Eval(interp, string);
  sprintf(string, "set MPa %.18e", 1e6*n / (m*m));   Tcl_Eval(interp, string);
  sprintf(string, "set psi %.18e", lb / (in*in));   Tcl_Eval(interp, string);
  sprintf(string, "set ksi %.18e", kip / (in*in));   Tcl_Eval(interp, string);
  sprintf(string, "set psf %.18e", lb / (ft*ft));   Tcl_Eval(interp, string);
  sprintf(string, "set ksf %.18e", kip / (ft*ft));   Tcl_Eval(interp, string);
  sprintf(string, "set pcf %.18e", lb / (ft*ft*ft));   Tcl_Eval(interp, string);
  sprintf(string, "set in2 %.18e", in*in);   Tcl_Eval(interp, string);
  sprintf(string, "set ft2 %.18e", ft*ft);   Tcl_Eval(interp, string);
  sprintf(string, "set mm2 %.18e", mm*mm);   Tcl_Eval(interp, string);
  sprintf(string, "set cm2 %.18e", cm*cm);   Tcl_Eval(interp, string);
  sprintf(string, "set m2 %.18e", m*m);   Tcl_Eval(interp, string);
  sprintf(string, "set in4 %.18e", in*in*in*in);   Tcl_Eval(interp, string);
  sprintf(string, "set ft4 %.18e", ft*ft*ft*ft);   Tcl_Eval(interp, string);
  sprintf(string, "set mm4 %.18e", mm*mm*mm*mm);   Tcl_Eval(interp, string);
  sprintf(string, "set cm4 %.18e", cm*cm*cm*cm);   Tcl_Eval(interp, string);
  sprintf(string, "set m4 %.18e", m*m*m*m);   Tcl_Eval(interp, string);
  sprintf(string, "set pi %.18e", 2.0*std::asin(1.0));   Tcl_Eval(interp, string);
  sprintf(string, "set PI %.18e", 2.0*std::asin(1.0));   Tcl_Eval(interp, string);
  (void)temperature; // unused variable
  // int res = simulationInfo.setForceUnit(force);
  // res += simulationInfo.setLengthUnit(length);
  // res += simulationInfo.setTimeUnit(time);
  // res += simulationInfo.setTemperatureUnit(temperature);

  return TCL_OK;
}
