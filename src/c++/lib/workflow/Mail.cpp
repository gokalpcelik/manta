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

#include "workflow/Mail.hpp"

#include <netdb.h>
#include <sys/socket.h>
#include <sys/time.h>
#include <unistd.h>

#include <cstring>
#include <sstream>

namespace workflow {

bool isValidMailAddress(const std::string& address) {
  const size_t at(address.find('@'));
  if (at == std::string::npos || at == 0 || at + 1 == address.size()) return false;
  if (address.find('@', at + 1) != std::string::npos) return false;
  return address.find_first_of(" \t\r\n<>,;") == std::string::npos;
}

namespace {

class SmtpConnection {
public:
  SmtpConnection() {
    addrinfo hints;
    std::memset(&hints, 0, sizeof(hints));
    hints.ai_family   = AF_UNSPEC;
    hints.ai_socktype = SOCK_STREAM;
    addrinfo* results(nullptr);
    if (getaddrinfo("localhost", "25", &hints, &results) != 0) return;
    for (addrinfo* info(results); info != nullptr && _socket < 0; info = info->ai_next) {
      const int fd(socket(info->ai_family, info->ai_socktype | SOCK_CLOEXEC, info->ai_protocol));
      if (fd < 0) continue;
      timeval timeout;
      timeout.tv_sec  = 10;
      timeout.tv_usec = 0;
      setsockopt(fd, SOL_SOCKET, SO_RCVTIMEO, &timeout, sizeof(timeout));
      setsockopt(fd, SOL_SOCKET, SO_SNDTIMEO, &timeout, sizeof(timeout));
      if (connect(fd, info->ai_addr, info->ai_addrlen) == 0) {
        _socket = fd;
      } else {
        close(fd);
      }
    }
    freeaddrinfo(results);
  }

  ~SmtpConnection() {
    if (_socket >= 0) close(_socket);
  }

  SmtpConnection(const SmtpConnection&) = delete;
  SmtpConnection& operator=(const SmtpConnection&) = delete;

  bool isOpen() const { return _socket >= 0; }

  bool send(const std::string& data) {
    size_t sent(0);
    while (sent < data.size()) {
      const ssize_t count(::send(_socket, data.data() + sent, data.size() - sent, MSG_NOSIGNAL));
      if (count <= 0) return false;
      sent += static_cast<size_t>(count);
    }
    return true;
  }

  /// read a complete reply \return true if its status code starts with the expected digit
  bool expect(const char digit) {
    while (true) {
      size_t end(_buffer.find('\n'));
      while (end == std::string::npos) {
        char          chunk[512];
        const ssize_t count(recv(_socket, chunk, sizeof(chunk), 0));
        if (count <= 0) return false;
        _buffer.append(chunk, static_cast<size_t>(count));
        end = _buffer.find('\n');
      }
      const std::string line(_buffer.substr(0, end));
      _buffer.erase(0, end + 1);
      // lines of a multi-line reply have '-' after the code
      if (line.size() > 3 && line[3] == '-') continue;
      return !line.empty() && line[0] == digit;
    }
  }

  bool command(const std::string& line, const char digit) { return send(line + "\r\n") && expect(digit); }

private:
  int         _socket = -1;
  std::string _buffer;
};

}  // namespace

std::string sendLocalMail(
    const std::vector<std::string>& recipients, const std::string& subject, const std::string& body) {
  char hostName[256] = "localhost";
  gethostname(hostName, sizeof(hostName) - 1);
  const std::string sender(std::string("manta-bot@") + hostName);

  SmtpConnection connection;
  if (!connection.isOpen()) return "can't connect to the mail server on localhost";
  if (!connection.expect('2') || !connection.command(std::string("HELO ") + hostName, '2') ||
      !connection.command("MAIL FROM:<" + sender + ">", '2')) {
    return "the mail server refused the message";
  }
  std::string to;
  for (const std::string& recipient : recipients) {
    if (!connection.command("RCPT TO:<" + recipient + ">", '2')) {
      return "the mail server refused the recipient " + recipient;
    }
    to += (to.empty() ? "" : ", ") + recipient;
  }
  if (!connection.command("DATA", '3')) return "the mail server refused the message";

  std::string message("From: " + sender + "\r\nTo: " + to + "\r\nSubject: " + subject + "\r\n\r\n");
  std::istringstream lines(body);
  std::string        line;
  while (std::getline(lines, line)) {
    // a line holding only "." ends the message, so leading dots are doubled
    if (!line.empty() && line[0] == '.') message += '.';
    message += line + "\r\n";
  }
  if (!connection.send(message) || !connection.command(".", '2')) return "the mail server refused the message";
  connection.command("QUIT", '2');
  return "";
}

}  // namespace workflow
