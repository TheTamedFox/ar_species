"""Lightweight workflow resource monitoring."""

import time
import threading
from pathlib import Path
import psutil


class PerformanceMonitor:
    """Sample workflow process-tree usage and system memory during execution."""

    def __init__(self):
        """Initialize counters, take a baseline sample and start the monitoring thread."""
        self.started = time.monotonic()
        self.previous = {}
        self.previous_time = None
        self.peak_rss = 0
        self.peak_cpu = None
        self.min_available = float("inf")
        self.max_swap = 0
        self.samples = 0
        self.error = None
        self.root = psutil.Process()
        self.stop = threading.Event()

        self.sample()

        self.worker = threading.Thread(
            target=self.monitor, daemon=True
        )
        self.worker.start()

    def sample(self):
        """Update sampled resource extrema using the current process tree."""
        now = time.monotonic()
        current = {}
        rss = 0

        processes = [self.root] + self.root.children(recursive=True)

        for process in processes:
            try:
                key = (process.pid, process.create_time())
                cpu = process.cpu_times()

                rss += process.memory_info().rss
                current[key] = cpu.user + cpu.system

            except (psutil.NoSuchProcess, psutil.AccessDenied):
                continue

        if self.previous_time is not None:
            elapsed = now - self.previous_time

            if elapsed > 0:
                # Estimate CPU usage only for processes observed in both samples.
                cpu = 100 * sum(
                    max(0, current[key] - self.previous[key])
                    for key in current.keys() & self.previous.keys()
                ) / elapsed

                self.peak_cpu = max(self.peak_cpu or 0, cpu)

        self.previous = current
        self.previous_time = now
        self.peak_rss = max(self.peak_rss, rss)

        self.min_available = min(
            self.min_available,
            psutil.virtual_memory().available
        )

        self.max_swap = max(
            self.max_swap, psutil.swap_memory().used
        )

        self.samples += 1

    def monitor(self):
        """Sample every two seconds until stopped or a monitoring error occurs."""
        while not self.stop.wait(2):
            try:
                self.sample()
            except Exception as error:
                self.error = repr(error)
                break

    def finish(self, status, log):
        """Stop the worker and append the sampled resource summary to existing logs."""
        self.stop.set()
        self.worker.join()

        elapsed = time.monotonic() - self.started
        gib = 1024 ** 3

        peak_cpu = (
            f"{self.peak_cpu:.1f}%"
            if self.peak_cpu is not None else "Not measured"
        )

        summary = "\n".join([
            "",
            "=== PERFORMANCE SUMMARY ===",
            f"Execution status: {status}",
            f"Runtime: {elapsed:.2f} seconds ({elapsed / 60:.2f} minutes)",
            f"Peak sampled process-tree RSS: {self.peak_rss / gib:.3f} GiB",
            f"Peak sampled CPU usage: {peak_cpu}",
            f"Minimum available system RAM: {self.min_available / gib:.3f} GiB",
            f"Maximum system swap used: {self.max_swap / gib:.3f} GiB",
            f"Resource samples: {self.samples}",
            "CPU scale: 100% = one logical CPU",
            "Sampling interval: 2 seconds",
            f"Monitoring error: {self.error or 'None'}",
            "",
        ])

        # Support both single and multiple Snakemake log paths.
        paths = log if isinstance(log, (list, tuple)) else [log]

        paths = sorted({
            Path(path).resolve() for path in paths
            if Path(path).is_file()
        })

        if not paths:
            raise RuntimeError("No existing Snakemake log found")

        for path in paths:
            with path.open("a", encoding="utf-8") as handle:
                handle.write(summary)

        print(summary)
