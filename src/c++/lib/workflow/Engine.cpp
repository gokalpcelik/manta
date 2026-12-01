//
// Manta - Structural Variant and Indel Caller
// Copyright (c) 2013-2019 Illumina, Inc.
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.
//
//

#include "workflow/Engine.hpp"

#include "workflow/Mail.hpp"
#include "workflow/Util.hpp"

#include <fcntl.h>
#include <poll.h>
#include <sys/file.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstring>
#include <ctime>
#include <deque>
#include <iostream>
#include <map>
#include <memory>

namespace workflow {

namespace {

typedef std::chrono::steady_clock Clock;

static const size_t  ERROR_TAIL_LINES(40);
static const int     SHUTDOWN_TIMEOUT_SECONDS(10);
static const char    STATE_COMPLETE[] = "complete";

volatile std::sig_atomic_t interruptSignal(0);
volatile std::sig_atomic_t hangupCount(0);

extern "C" void handleInterrupt(int signalNumber) {
  interruptSignal = signalNumber;
}

extern "C" void handleHangup(int) {
  hangupCount = hangupCount + 1;
}

/// installs signal handlers for the lifetime of the object
class SignalGuard {
public:
  SignalGuard() {
    interruptSignal = 0;
    hangupCount     = 0;
    install(SIGINT, handleInterrupt, _oldInt);
    install(SIGTERM, handleInterrupt, _oldTerm);
    install(SIGHUP, handleHangup, _oldHup);
  }

  ~SignalGuard() {
    sigaction(SIGINT, &_oldInt, nullptr);
    sigaction(SIGTERM, &_oldTerm, nullptr);
    sigaction(SIGHUP, &_oldHup, nullptr);
  }

private:
  static void install(const int signalNumber, void (*handler)(int), struct sigaction& old) {
    struct sigaction action;
    std::memset(&action, 0, sizeof(action));
    action.sa_handler = handler;
    sigemptyset(&action.sa_mask);
    sigaction(signalNumber, &action, &old);
  }

  struct sigaction _oldInt, _oldTerm, _oldHup;
};

std::string timeStamp() {
  const std::time_t now(std::time(nullptr));
  std::tm           parts;
  gmtime_r(&now, &parts);
  char buffer[32];
  std::strftime(buffer, sizeof(buffer), "%Y-%m-%dT%H:%M:%SZ", &parts);
  return buffer;
}

std::string joinCommand(const std::vector<std::string>& command) {
  std::string result;
  for (const std::string& word : command) {
    if (!result.empty()) result += ' ';
    const bool isPlain(
        !word.empty() && word.find_first_not_of(
                             "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_+-=.,/:@%") ==
                             std::string::npos);
    if (isPlain) {
      result += word;
      continue;
    }
    result += '\'';
    for (const char c : word) {
      if (c == '\'') {
        result += "'\\''";
      } else {
        result += c;
      }
    }
    result += '\'';
  }
  return result;
}

/// an append-only file descriptor
class AppendFile {
public:
  void open(const std::string& path) {
    close();
    _fd = ::open(path.c_str(), O_WRONLY | O_CREAT | O_APPEND | O_CLOEXEC, 0666);
    if (_fd < 0) throw std::runtime_error("Can't open log file: " + path);
  }

  ~AppendFile() { close(); }

  void write(const std::string& data) {
    if (_fd < 0) return;
    size_t done(0);
    while (done < data.size()) {
      const ssize_t count(::write(_fd, data.data() + done, data.size() - done));
      if (count < 0) {
        if (errno == EINTR) continue;
        return;
      }
      done += static_cast<size_t>(count);
    }
  }

  void close() {
    if (_fd >= 0) ::close(_fd);
    _fd = -1;
  }

  int fd() const { return _fd; }

private:
  int _fd = -1;
};

enum class State { WAITING, RUNNING, RETRY_WAIT, COMPLETE, FAILED };

struct TaskStatus {
  State                   state    = State::WAITING;
  unsigned                attempts = 0;
  pid_t                   pid      = -1;
  int                     errorFd  = -1;
  bool                    isExited = false;
  int                     exitStatus = 0;
  Clock::time_point       retryTime;
  std::string             partialLine;
  std::deque<std::string> errorTail;
};

class Engine {
public:
  Engine(const TaskGraph& tasks, const EngineOptions& options)
    : _tasks(tasks),
      _options(options),
      _status(tasks.size()),
      _stateDir(joinPath(options.dataDir, "state")),
      _logDir(joinPath(options.dataDir, "logs")),
      _statePath(joinPath(_stateDir, "tasks.tsv")) {
    char hostName[256] = "unknown";
    gethostname(hostName, sizeof(hostName) - 1);
    _hostName = hostName;
  }

  int run() {
    checkTaskResources(_tasks, _options);
    if (_options.isDryRun) return dryRun();

    ensureDir(_stateDir);
    ensureDir(_logDir);
    lock();

    _log.open(joinPath(_logDir, "workflow_log.txt"));
    _warningLog.open(joinPath(_options.runDir, "workflow.warning.log.txt"));
    _errorLog.open(joinPath(_options.runDir, "workflow.error.log.txt"));
    _stdoutLog.open(joinPath(_logDir, "tasks_stdout_log.txt"));
    _stderrLog.open(joinPath(_logDir, "tasks_stderr_log.txt"));

    // the exit code file only exists once the workflow has ended
    const std::string exitCodePath(joinPath(_options.runDir, "workflow.exitcode.txt"));
    if (pathExists(exitCodePath) && std::remove(exitCodePath.c_str()) != 0) {
      throw std::runtime_error("Can't remove file: " + exitCodePath);
    }

    int result(1);
    try {
      result = execute();
    } catch (const std::exception& e) {
      error(e.what());
    }
    OutputFile exitCode(exitCodePath);
    exitCode.write(std::to_string(result) + "\n");
    exitCode.close();
    return result;
  }

private:
  int execute() {
    loadState();

    const SignalGuard signalGuard;
    const auto        startTime(Clock::now());
    info("Starting workflow with " + std::to_string(_options.cores) + " cores and " +
         (_options.memMb == UNLIMITED_MEM_MB ? std::string("unlimited")
                                             : std::to_string(_options.memMb) + " MB of") +
         " memory");

    while (true) {
      if (interruptSignal != 0) {
        shutdown();
        error("Workflow stopped by signal " + std::to_string(static_cast<int>(interruptSignal)));
        mail("workflow interrupted", "The workflow was stopped by a signal.");
        return 1;
      }
      if (hangupCount != 0) {
        hangupCount = 0;
        warning("Ignoring hangup signal (SIGHUP)");
      }
      startTasks();
      if (activeCount() == 0) break;
      waitForEvents();
    }

    size_t incomplete(0);
    for (const TaskStatus& status : _status) {
      if (status.state != State::COMPLETE) incomplete++;
    }
    const long seconds(
        std::chrono::duration_cast<std::chrono::seconds>(Clock::now() - startTime).count());
    if (_isFailed || incomplete != 0) {
      error("Workflow failed: " + std::to_string(incomplete) + " tasks not completed after " +
            std::to_string(seconds) + " sec. See " + joinPath(_logDir, "tasks_stderr_log.txt"));
      return 1;
    }
    info("Workflow successfully completed all tasks. Elapsed time: " + std::to_string(seconds) + " sec");
    mail("workflow successfully completed", _options.successMessage);
    return 0;
  }

  int dryRun() const {
    for (const Task& task : _tasks) {
      std::cout << task.label << '\t';
      if (task.isListTask()) {
        std::cout << "write list of " << task.listItems.size() << " files: " << task.listFile;
      } else {
        std::cout << joinCommand(task.command);
      }
      std::cout << '\n';
    }
    std::cout.flush();
    return std::cout ? 0 : 1;
  }

  /// prevent two processes from working in the same run directory
  void lock() {
    const std::string path(joinPath(_options.dataDir, "active_process.txt"));
    _lockFd = ::open(path.c_str(), O_RDWR | O_CREAT | O_CLOEXEC, 0666);
    if (_lockFd < 0) throw std::runtime_error("Can't create lock file: " + path);
    if (flock(_lockFd, LOCK_EX | LOCK_NB) != 0) {
      close(_lockFd);
      _lockFd = -1;
      throw std::runtime_error("Another manta process is working in this run directory (lock file " + path + ")");
    }
    const std::string text(_hostName + " " + std::to_string(getpid()) + " " + timeStamp() + "\n");
    if (ftruncate(_lockFd, 0) != 0 || ::write(_lockFd, text.data(), text.size()) < 0) {
      throw std::runtime_error("Can't write lock file: " + path);
    }
  }

  void loadState() {
    std::set<std::string> completed;
    if (_options.isContinue && isFile(_statePath)) {
      for (const std::string& line : readLines(_statePath)) {
        const size_t tab(line.find('\t'));
        // a line without a newline was only partly written
        if (tab == std::string::npos || line.back() != '\n') continue;
        if (line.compare(tab + 1, std::string::npos, std::string(STATE_COMPLETE) + "\n") == 0) {
          completed.insert(line.substr(0, tab));
        }
      }
    }

    std::set<std::string> reset(_options.resetTasks);
    for (size_t index(0); index < _tasks.size(); ++index) {
      const Task& task(_tasks[index]);
      bool        isReset(reset.count(task.label) != 0);
      for (const std::string& dependency : task.dependencies) {
        // tasks follow their dependencies, so resets propagate in one pass
        if (reset.count(dependency)) isReset = true;
      }
      if (isReset) reset.insert(task.label);
      if (!isReset && completed.count(task.label)) _status[index].state = State::COMPLETE;
      _index[task.label] = index;
    }

    // rewrite the record so that it only holds the retained tasks
    const std::string tmpPath(_statePath + ".tmp");
    {
      OutputFile out(tmpPath);
      unsigned   retained(0);
      for (size_t index(0); index < _tasks.size(); ++index) {
        if (_status[index].state != State::COMPLETE) continue;
        out.write(_tasks[index].label + '\t' + STATE_COMPLETE + '\n');
        retained++;
      }
      out.close();
      if (retained) info("Continuing: " + std::to_string(retained) + " tasks are already complete");
    }
    if (std::rename(tmpPath.c_str(), _statePath.c_str()) != 0) {
      throw std::runtime_error("Can't write task state file: " + _statePath);
    }
    _stateLog.open(_statePath);
  }

  bool isReady(const size_t index) const {
    for (const std::string& dependency : _tasks[index].dependencies) {
      const auto iter(_index.find(dependency));
      if (iter == _index.end()) {
        throw std::logic_error("Unknown task dependency: " + dependency);
      }
      if (_status[iter->second].state != State::COMPLETE) return false;
    }
    return true;
  }

  size_t activeCount() const {
    size_t count(0);
    for (const TaskStatus& status : _status) {
      if (status.state == State::RUNNING || status.state == State::RETRY_WAIT) count++;
    }
    return count;
  }

  void complete(const size_t index) {
    _status[index].state = State::COMPLETE;
    _stateLog.write(_tasks[index].label + '\t' + STATE_COMPLETE + '\n');
    info("Completed task: '" + _tasks[index].label + "'");
  }

  void fail(const size_t index, const std::string& reason) {
    TaskStatus& status(_status[index]);
    const Task& task(_tasks[index]);
    std::string message("Failed to complete task: '" + task.label + "', " + reason);
    if (!task.isListTask()) message += ", command: " + joinCommand(task.command);
    if (status.attempts <= TASK_RETRY_COUNT && !task.isListTask()) {
      warning(message + ". Retry " + std::to_string(status.attempts) + " of " +
              std::to_string(TASK_RETRY_COUNT) + " in " + std::to_string(_options.retryDelaySeconds) + " sec");
      status.state     = State::RETRY_WAIT;
      status.retryTime = Clock::now() + std::chrono::seconds(_options.retryDelaySeconds);
      return;
    }
    status.state = State::FAILED;
    releaseResources(index);
    error(message);
    if (!status.errorTail.empty()) {
      error("Last " + std::to_string(status.errorTail.size()) + " lines of stderr from task '" + task.label +
            "':");
      for (const std::string& line : status.errorTail) error("  " + line);
    }
    if (!_isFailed) {
      error("No further tasks will be started, waiting for running tasks to finish");
      mail("task failed", message);
    }
    _isFailed = true;
  }

  void startTasks() {
    // retries keep the resources they already hold
    for (size_t index(0); index < _tasks.size(); ++index) {
      TaskStatus& status(_status[index]);
      if (status.state == State::RETRY_WAIT && Clock::now() >= status.retryTime) launch(index);
    }

    // list files need no resources and may make further tasks ready
    std::vector<size_t> ready;
    for (size_t index(0); index < _tasks.size(); ++index) {
      if (_isFailed) return;
      if (_status[index].state != State::WAITING || !isReady(index)) continue;
      if (_tasks[index].isListTask()) {
        writeList(index);
      } else {
        ready.push_back(index);
      }
    }

    // largest core requests first, smaller tasks fill the remaining capacity
    std::stable_sort(ready.begin(), ready.end(), [this](const size_t a, const size_t b) {
      return _tasks[a].cores > _tasks[b].cores;
    });
    for (const size_t index : ready) {
      if (_isFailed) return;
      const Task& task(_tasks[index]);
      if (task.cores > _options.cores - _usedCores || task.memMb > _options.memMb - _usedMemMb) continue;
      _usedCores += task.cores;
      _usedMemMb += task.memMb;
      launch(index);
    }

    // completed list files can leave nothing running while tasks are ready
    if (activeCount() == 0 && !_isFailed) {
      for (size_t index(0); index < _tasks.size(); ++index) {
        if (_status[index].state == State::WAITING && isReady(index)) {
          startTasks();
          return;
        }
      }
    }
  }

  void releaseResources(const size_t index) {
    _usedCores -= _tasks[index].cores;
    _usedMemMb -= _tasks[index].memMb;
  }

  void writeList(const size_t index) {
    const Task& task(_tasks[index]);
    info("Writing list file task: '" + task.label + "'");
    try {
      OutputFile out(task.listFile);
      for (const std::string& item : task.listItems) out.write(item + '\n');
      out.close();
    } catch (const std::exception& e) {
      _status[index].attempts = TASK_RETRY_COUNT + 1;
      fail(index, e.what());
      return;
    }
    complete(index);
  }

  void launch(const size_t index) {
    TaskStatus& status(_status[index]);
    const Task& task(_tasks[index]);
    status.attempts++;
    status.state    = State::RUNNING;
    status.isExited = false;
    status.partialLine.clear();
    status.errorTail.clear();
    info("Launching task: '" + task.label + "' command: " + joinCommand(task.command));

    std::vector<char*> argv;
    for (const std::string& word : task.command) argv.push_back(const_cast<char*>(word.c_str()));
    argv.push_back(nullptr);

    int errorPipe[2];
    if (pipe2(errorPipe, O_CLOEXEC) != 0) {
      fail(index, std::string("can't create pipe: ") + std::strerror(errno));
      return;
    }
    const pid_t pid(fork());
    if (pid == 0) {
      // only async-signal-safe calls are allowed here
      setpgid(0, 0);
      const int input(::open("/dev/null", O_RDONLY));
      if (input >= 0) dup2(input, STDIN_FILENO);
      dup2(_stdoutLog.fd(), STDOUT_FILENO);
      dup2(errorPipe[1], STDERR_FILENO);
      execvp(argv[0], argv.data());
      static const char message[] = "failed to execute task program\n";
      if (::write(STDERR_FILENO, message, sizeof(message) - 1) < 0) _exit(126);
      _exit(127);
    }
    close(errorPipe[1]);
    if (pid < 0) {
      close(errorPipe[0]);
      fail(index, std::string("can't create process: ") + std::strerror(errno));
      return;
    }
    // also set the group here, in case a signal arrives before the child has done so
    setpgid(pid, pid);
    status.pid     = pid;
    status.errorFd = errorPipe[0];
    fcntl(status.errorFd, F_SETFL, O_NONBLOCK);
  }

  void addErrorLine(const size_t index, const std::string& line) {
    TaskStatus& status(_status[index]);
    _stderrLog.write("[" + timeStamp() + "] [" + _hostName + "] [" + _tasks[index].label + "] " + line + "\n");
    status.errorTail.push_back(line);
    if (status.errorTail.size() > ERROR_TAIL_LINES) status.errorTail.pop_front();
  }

  /// copy available stderr output of a task to the log \return false once the stream has ended
  bool readErrorStream(const size_t index) {
    TaskStatus& status(_status[index]);
    char        buffer[4096];
    while (true) {
      const ssize_t count(read(status.errorFd, buffer, sizeof(buffer)));
      if (count < 0) {
        if (errno == EINTR) continue;
        return errno == EAGAIN;
      }
      if (count == 0) return false;
      status.partialLine.append(buffer, static_cast<size_t>(count));
      size_t begin(0);
      size_t end(0);
      while ((end = status.partialLine.find('\n', begin)) != std::string::npos) {
        addErrorLine(index, status.partialLine.substr(begin, end - begin));
        begin = end + 1;
      }
      status.partialLine.erase(0, begin);
    }
  }

  void closeErrorStream(const size_t index) {
    TaskStatus& status(_status[index]);
    if (status.errorFd < 0) return;
    if (!status.partialLine.empty()) {
      addErrorLine(index, status.partialLine);
      status.partialLine.clear();
    }
    close(status.errorFd);
    status.errorFd = -1;
  }

  void waitForEvents() {
    std::vector<pollfd> fds;
    std::vector<size_t> owners;
    for (size_t index(0); index < _tasks.size(); ++index) {
      if (_status[index].state != State::RUNNING || _status[index].errorFd < 0) continue;
      fds.push_back({_status[index].errorFd, POLLIN, 0});
      owners.push_back(index);
    }
    if (poll(fds.data(), fds.size(), 100) > 0) {
      for (size_t i(0); i < fds.size(); ++i) {
        if (fds[i].revents == 0) continue;
        if (!readErrorStream(owners[i])) closeErrorStream(owners[i]);
      }
    }

    for (size_t index(0); index < _tasks.size(); ++index) {
      TaskStatus& status(_status[index]);
      if (status.state != State::RUNNING) continue;
      int         exitStatus(0);
      const pid_t result(waitpid(status.pid, &exitStatus, WNOHANG));
      if (result == 0) continue;
      if (result < 0 && errno == EINTR) continue;
      if (status.errorFd >= 0) {
        readErrorStream(index);
        closeErrorStream(index);
      }
      status.pid = -1;
      if (result > 0 && WIFEXITED(exitStatus) && WEXITSTATUS(exitStatus) == 0) {
        releaseResources(index);
        complete(index);
      } else if (result > 0 && WIFSIGNALED(exitStatus)) {
        fail(index, "terminated by signal " + std::to_string(WTERMSIG(exitStatus)));
      } else {
        fail(index, "exit code " + std::to_string(result > 0 ? WEXITSTATUS(exitStatus) : -1));
      }
    }

    // after a failure no more retries are waited for
    if (_isFailed) {
      for (size_t index(0); index < _tasks.size(); ++index) {
        if (_status[index].state == State::RETRY_WAIT) {
          _status[index].state = State::FAILED;
          releaseResources(index);
        }
      }
    }
  }

  void signalTasks(const int signalNumber) {
    for (const TaskStatus& status : _status) {
      if (status.state == State::RUNNING && status.pid > 0) kill(-status.pid, signalNumber);
    }
  }

  void shutdown() {
    warning("Stopping all running tasks");
    signalTasks(SIGTERM);
    const auto deadline(Clock::now() + std::chrono::seconds(SHUTDOWN_TIMEOUT_SECONDS));
    bool       isKilled(false);
    while (true) {
      size_t running(0);
      for (TaskStatus& status : _status) {
        if (status.state != State::RUNNING || status.pid <= 0) continue;
        if (waitpid(status.pid, nullptr, WNOHANG) == 0) {
          running++;
        } else {
          status.state = State::FAILED;
        }
      }
      if (running == 0) return;
      if (!isKilled && Clock::now() >= deadline) {
        signalTasks(SIGKILL);
        isKilled = true;
      }
      poll(nullptr, 0, 50);
    }
  }

  void write(const std::string& level, const std::string& message, AppendFile* extraLog) {
    const std::string line("[" + timeStamp() + "] [" + _hostName + "] " + level + message + "\n");
    _log.write(line);
    if (extraLog != nullptr) extraLog->write(line);
    if (!_options.isQuiet) std::cerr << line;
  }

  void info(const std::string& message) { write("", message, nullptr); }
  void warning(const std::string& message) { write("[WARNING] ", message, &_warningLog); }
  void error(const std::string& message) { write("[ERROR] ", message, &_errorLog); }

  void mail(const std::string& subject, const std::string& body) {
    if (_options.mailTo.empty()) return;
    const std::string failure(sendLocalMail(
        _options.mailTo, "[manta] " + subject, body + "\nRun directory: " + _options.runDir + "\n"));
    if (!failure.empty()) warning("Could not send notification mail: " + failure);
  }

  const TaskGraph&              _tasks;
  const EngineOptions&          _options;
  std::vector<TaskStatus>       _status;
  std::map<std::string, size_t> _index;
  const std::string             _stateDir;
  const std::string             _logDir;
  const std::string             _statePath;
  std::string                   _hostName;
  AppendFile                    _log, _warningLog, _errorLog, _stdoutLog, _stderrLog, _stateLog;
  int                           _lockFd    = -1;
  unsigned                      _usedCores = 0;
  long                          _usedMemMb = 0;
  bool                          _isFailed  = false;

public:
  ~Engine() {
    if (_lockFd >= 0) close(_lockFd);
  }
};

}  // namespace

void checkTaskResources(const TaskGraph& tasks, const EngineOptions& options) {
  for (const Task& task : tasks) {
    if (task.cores > options.cores || task.memMb > options.memMb) {
      throw std::runtime_error(
          "Task '" + task.label + "' needs " + std::to_string(task.cores) + " cores and " +
          std::to_string(task.memMb) + " MB of memory, which exceeds the resources available to the " +
          "workflow (" + std::to_string(options.cores) + " cores, " + std::to_string(options.memMb) +
          " MB). Increase -j or -g.");
    }
  }
}

int runTaskGraph(const TaskGraph& tasks, const EngineOptions& options) {
  Engine engine(tasks, options);
  return engine.run();
}

}  // namespace workflow
