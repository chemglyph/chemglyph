"""Drawing in child processes, for the hosted server.

RDKit code cannot be interrupted from Python, so each drawing runs in a
child that is killed when it takes too long or uses too much memory; the
server itself stays up. Children are kept between calls.
"""

from __future__ import annotations

import multiprocessing
from collections.abc import Callable
from typing import Any

import anyio
import anyio.to_thread

# Seconds a new child may take to start and import RDKit. This is not part
# of the time a drawing may take.
START_TIMEOUT = 60.0


class WorkerError(Exception):
    """A drawing did not finish; the message is meant for the user."""


def _serve(connection, setup: Callable[[], None] | None, memory_mb: int) -> None:
    try:
        import resource

        limit = memory_mb * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
    except (ImportError, ValueError, OSError):
        pass  # not available on this system; the time limit still holds
    if setup is not None:
        setup()
    connection.send("ready")
    while True:
        try:
            function, arguments = connection.recv()
        except EOFError:
            return
        try:
            reply = True, function(*arguments)
        except MemoryError:
            reply = False, "the drawing needs too much memory"
        except Exception as exc:  # reported to the caller, not raised here
            reply = False, f"{type(exc).__name__} while drawing"
        connection.send(reply)


class _Worker:
    def __init__(self, setup: Callable[[], None] | None, memory_mb: int) -> None:
        self.setup, self.memory_mb = setup, memory_mb
        self.start()

    def start(self) -> None:
        context = multiprocessing.get_context("spawn")
        self.connection, child = context.Pipe()
        self.process = context.Process(
            target=_serve, args=(child, self.setup, self.memory_mb), daemon=True
        )
        self.process.start()
        child.close()
        self.ready = False

    def stop(self) -> None:
        self.process.kill()
        self.process.join()
        self.connection.close()

    def call(self, function: Callable, arguments: tuple, timeout: float) -> Any:
        try:
            if not self.ready:
                if not self.connection.poll(START_TIMEOUT):
                    raise WorkerError("the drawing could not be started")
                self.connection.recv()
                self.ready = True
            self.connection.send((function, arguments))
            if not self.connection.poll(timeout):
                raise WorkerError(f"the drawing took longer than {timeout:g} seconds")
            done, value = self.connection.recv()
        except (EOFError, OSError) as exc:
            self.stop()
            self.start()
            raise WorkerError("the drawing failed") from exc
        except WorkerError:
            self.stop()
            self.start()
            raise
        if not done:
            raise WorkerError(value)
        return value


class WorkerPool:
    """A few workers and a bounded queue in front of them."""

    def __init__(
        self,
        size: int = 2,
        timeout: float = 20.0,
        waiting: int = 40,
        memory_mb: int = 2048,
        setup: Callable[[], None] | None = None,
    ) -> None:
        self.timeout, self.waiting = timeout, waiting
        self.idle = [_Worker(setup, memory_mb) for _ in range(size)]
        self.all = list(self.idle)
        self.slots = anyio.CapacityLimiter(size)
        self.queued = 0

    async def run(self, function: Callable, *arguments: Any) -> Any:
        """Run ``function`` in a worker; :class:`WorkerError` if it fails."""
        if self.queued >= self.waiting:
            raise WorkerError("the server is busy, try again in a minute")
        self.queued += 1
        try:
            async with self.slots:
                worker = self.idle.pop()
                try:
                    # Not abandoned on cancellation: the worker must be free
                    # again before anyone else gets it.
                    return await anyio.to_thread.run_sync(
                        worker.call, function, arguments, self.timeout
                    )
                finally:
                    self.idle.append(worker)
        finally:
            self.queued -= 1

    def close(self) -> None:
        for worker in self.all:
            worker.stop()
