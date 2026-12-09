/*
 * This file is part of tiberCAD.
 *
 * tiberCAD is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * tiberCAD is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.
 */

/*!
 * \file Messages.C
 * \brief tiberCAD API implementation.
 */


#include <boost/version.hpp>
#include <boost/filesystem/operations.hpp>

#include "tibercad/io/Messages.h"
#include "tibercad/io/TeeStream.h"
#include "tibercad/base/TypeDefs.h"
#include "tibercad/base/InitFailedException.h"
#include "tibercad/utils/Utils.h"
#include "tibercad/base/tiber_config.h"

#include "libmesh/parallel.h"

#include <vector>

#ifdef _WIN32
#include <windows.h>
#endif

namespace
{
#ifndef _WIN32
  const char* red     = "\033[1;31m";
  const char* green   = "\033[1;32m";
  const char* yellow  = "\033[1;33m";
  const char* redb    = "\033[1;41m";
  const char* greenb  = "\033[1;42m";
  const char* yellowb = "\033[1;43m";
  const char* blue    = "\033[1;34m";
  const char* white   = "\033[1;37m";
  const char* normal  = "\033[0m";
#else
  const char* red     = "";
  const char* yellow  = "";
  const char* redb    = "";
  const char* yellowb = "";
  const char* blue    = "";
  const char* white   = "";
  const char* normal  = "";
#endif

}

using namespace std;


const string
Messages::endl = "\n";

const int
Messages::_max_width = 80;

int
Messages::_indent = 0;

const int
Messages::_indent_width = 2;

int
Messages::_error_count = 0;

int
Messages::_warning_count = 0;

bool
Messages::_interactive = false;

bool
Messages::_stop_on_warning = false;


ofstream
Messages::_log;

ostream*
Messages::_cout(&std::cout);

ofstream
Messages::nullstream("/dev/null");

libMesh::Parallel::Communicator*
Messages::_mpi_comm;

int
Messages::_rank = 0;



Messages::Messages(void) :
  _indent_loc(0)
{
}


void
Messages::print_statistics(void)
{
  ostringstream os;
  os << _warning_count << " warnings during run\n"
      << _error_count << " errors detected";
  newline();
  info(os.str());
  newline();
}


void
Messages::set_stdout(std::ostream& os)
{
  _cout = &os;
}


void
Messages::set_log_file(const string& logfile, libMesh::Parallel::Communicator& comm, int rank)
{
  using namespace boost::filesystem;

  _mpi_comm = &comm;
  _rank = rank;

#if BOOST_VERSION >= 104700
  path logpath(logfile);
#else
  path logpath(logfile, native);
#endif
#if defined(_WIN32)
  logpath = logpath.parent_path();
#else
  logpath.remove_filename();
#endif
  if (logpath.string().size() > 0)
  {
    if (!exists(logpath))
    {
      // we catch any error here without doing anything yet
      try {
        create_directories(logpath);
      }
      catch (...) {}
    }

    if (!(exists(logpath) && is_directory(logpath)))
    {
      string msg("Cannot create or use directory '");
      msg += logpath.string() + "' for logging.";
      throw InitFailedException(msg);
    }
  }

  _log.open(logfile.c_str());
  if (_log.fail() || !_log.good())
    throw InitFailedException("cannot open logfile for writing.");

  if (_mpi_comm->rank() == _rank)
  {
    time_t now;
    time(&now);
    _log << Messages::endl;
    _log << "Log start: " << ctime(&now) << Messages::endl;
    _log << Messages::endl;
  }
}


void
Messages::close_log_file(void)
{
  if (_mpi_comm->rank() == _rank)
  {
    time_t now;
    time(&now);
    _log << Messages::endl;
    _log << "Log end: " << ctime(&now) << Messages::endl;
    _log << Messages::endl;
  }
  _log.close();
}


void
Messages::set_communicator(libMesh::Parallel::Communicator& comm, int rank)
{
  _mpi_comm = &comm;
  _rank = rank;
}



void
Messages::warning(const string& msg)
{
  if (_mpi_comm->rank() == _rank)
  {
    TeeStream ts(*_cout, _log);
    ts << Messages::endl;
#ifdef _WIN32
    HANDLE hstdout = GetStdHandle(STD_OUTPUT_HANDLE);
    CONSOLE_SCREEN_BUFFER_INFO csbi;
    GetConsoleScreenBufferInfo(hstdout, &csbi);
    SetConsoleTextAttribute(hstdout, FOREGROUND_GREEN | FOREGROUND_BLUE);
#else
    *_cout << yellowb;
#endif
    _log << "*** ";
    ts << "Warning: ";
#ifdef _WIN32
    SetConsoleTextAttribute(hstdout, csbi.wAttributes);
#else
    *_cout << normal;
#endif
    ts << msg << endl << flush;

    if (stop_on_warning())
    {
      *_cout << "press any key to continue ...";
      cin.get();
    }
  }

  _warning_count++;
}



void
Messages::error(const string& msg)
{
  TeeStream ts(cerr, _log);
  ts << Messages::endl;
#ifdef _WIN32
  HANDLE hstdout = GetStdHandle(STD_OUTPUT_HANDLE);
  CONSOLE_SCREEN_BUFFER_INFO csbi;
  GetConsoleScreenBufferInfo(hstdout, &csbi);
  SetConsoleTextAttribute(hstdout, FOREGROUND_RED);
#else
  cerr << redb;
#endif
  _log << "*** ";
  ts << "ERROR: ";
#ifdef _WIN32
  SetConsoleTextAttribute(hstdout, csbi.wAttributes);
#else
  cerr << normal;
#endif
  ts << msg << endl << flush;

  if (interactive())
  {
    *_cout << "press any key to continue ...";
    cin.get();
  }

  _error_count++;
}



void
Messages::hint(const string& msg, bool newline)
{
  if (_mpi_comm->rank() == _rank)
  {

    vector<string> lines;
    Utils::tokenize(msg, lines, "\n");

    TeeStream ts(*_cout, _log);
    ts << Messages::endl;

#ifdef _WIN32
    HANDLE hstdout = GetStdHandle(STD_OUTPUT_HANDLE);
    CONSOLE_SCREEN_BUFFER_INFO csbi;
    GetConsoleScreenBufferInfo(hstdout, &csbi);
    SetConsoleTextAttribute(hstdout, FOREGROUND_GREEN);
#else
    *_cout << greenb;
#endif
    _log << "*** ";
    ts << "HINT:";
#ifdef _WIN32
    SetConsoleTextAttribute(hstdout, csbi.wAttributes);
#else
    *_cout << normal;
    *_cout << green;
#endif

    ts << " ";

    size_t nl = lines.size();

    for (size_t l = 0; l < nl; l++)
    {
      ts << lines[l];
      if (newline || (l < nl - 1)) ts << endl;

      ts << flush;
    }

#ifndef _WIN32
    *_cout << normal;
#endif

  }

}


thread_local const Messages::ScopedInfoFilter* Messages::ScopedInfoFilter::_current = nullptr;

Messages::ScopedInfoFilter::ScopedInfoFilter(Predicate suppress) noexcept
  : _suppress(suppress), _previous(_current)
{
  _current = this;
}

Messages::ScopedInfoFilter::~ScopedInfoFilter() noexcept
{
  _current = _previous;
}

void
Messages::info(const string& msg, bool newline)
{
  for (auto filter = ScopedInfoFilter::_current; filter != nullptr; filter = filter->_previous)
    if (filter->_suppress != nullptr && filter->_suppress(msg))
      return;
  if (_mpi_comm->rank() == _rank)
  {
    static bool contd = false;

    vector<string> lines;
    Utils::tokenize(msg, lines, "\n");

    TeeStream ts(*_cout, _log);

    size_t nl = lines.size();

    for (size_t l = 0; l < nl; l++)
    {
      if (!contd)
        for (int i = 0; i < _indent * _indent_width; i++)
          ts << " ";
      ts << lines[l];
      if (newline || (l < nl - 1)) ts << endl;

      ts << flush;
    }

    if (newline) contd = false;
    else contd = true;
  }

}



Messages::~Messages(void)
{
  //newline();
  _indent -= _indent_loc;
}



void
Messages::indent(void)
{
  if (_mpi_comm->rank() == _rank)
  {
    _indent_loc++;
    _indent++;
  }
}



void
Messages::unindent(void)
{
  if ((_mpi_comm->rank() == _rank) && (_indent_loc > 0))
  {
    _indent_loc--;
    _indent--;
  }
}

void
Messages::debug([[maybe_unused]] const string& msg)
{
#ifdef DEBUG
  TeeStream ts(cerr, _log);
  ts << "DEBUG: " << msg <<  endl << flush;
#endif
}


void
Messages::newline(void)
{
  if (_mpi_comm->rank() == _rank)
  {
    TeeStream ts(*_cout, _log);
    ts << endl << flush;
  }
}

void
Messages::frameline(const std::string& start, const char ch, const std::string& name)
{
  if (_mpi_comm->rank() == _rank)
  {
    //ostringstream os;
    //os << start;
    //os.fill(ch);
    //os.width(Messages::available_width() - start.length());
    //os << "" << Messages::endl;

    int w = Messages::available_width();
    int wn = name.length();
    int wc = wn > 0 ? 2 : 0;
    string s;
    s.reserve(w);
    s += start;
    w -= start.length() + 2*wc + name.length();
    for (int i = 0; i < w / 2; i++)
      s += ch;
    if (wn > 0) s += " (";
    s += name;
    if (wn > 0) s += ") ";
    for (int i = 0; i < (w / 2 + w % 2); i++)
      s += ch;
    Messages::info(s);
  }

}

