# -*- coding: utf-8 -*-


# =============================================================================
# STANDARD IMPORTS
# =============================================================================
import sys

from pathlib import Path


# =============================================================================
# CUSTOM IMPORTS
# =============================================================================




# =============================================================================
# TERMINAL LOGGING
# =============================================================================
def get_log_filename(run_dir: Path) -> Path:
    log_index = 0

    while True:
        log_file = (run_dir / f"terminal_output{log_index}.txt").resolve()
    
        if not log_file.exists():
            break
    
        log_index += 1

    return log_file

# TeeStream writes the terminal output to multiple streams (like the terminal
#   and a log file.) It is used by TeeOutput so print() writes to both the 
#   terminal and the log file.
class TeeStream:

    def __init__(self, *streams):
        self.streams = streams

    def write(self, data):
        for stream in self.streams:
            stream.write(data)
        return len(data)

    def flush(self):
        for stream in self.streams:
            stream.flush()

    def isatty(self):
        return (any(getattr(stream, "isatty", lambda: False)()
                    for stream in self.streams))

# TeeOuput is a "context manager that duplicates stdout and stderr to a log
#   file."
class TeeOutput:


    def __init__(self, logPath):
        self.logPath = Path(logPath)
        self.logFile = None
        self.oldStdout = None
        self.oldStderr = None

    def __enter__(self):
        self.logPath.parent.mkdir(parents=True, exist_ok=True)
        self.logFile = open(self.logPath, "w", encoding="utf-8")
        self.oldStdout = sys.stdout
        self.oldStderr = sys.stderr
        sys.stdout = TeeStream(self.oldStdout, self.logFile)
        sys.stderr = TeeStream(self.oldStderr, self.logFile)
        return self

    def __exit__(self, excType, excValue, tracebackObj):
        sys.stdout = self.oldStdout
        sys.stderr = self.oldStderr

        if self.logFile is not None:
            self.logFile.flush()
            self.logFile.close()

        return False

