"""Shared helpers for the RDKit check scripts in this directory: building
the driver programs, running them on all CPUs, comparing item by item in
a process pool, and caching RDKit's results between runs.

The scripts import this as a sibling module (`import checklib`), which
works when they are run as `uv run tools/check_<area>.py` or
`python tools/<script>.py`.

Timings printed by the scripts are summed over the separate processes; with
several processes sharing the CPUs they come out larger than a run on an
idle machine, so compare speeds with `--jobs 1`.
"""

import argparse
import hashlib
import multiprocessing
import multiprocessing.pool
import os
import pickle
import resource
import subprocess
import time
from collections.abc import Callable, Iterable, Sequence
from concurrent.futures import ThreadPoolExecutor
from typing import Any

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE_DIR = os.path.join(
    os.environ.get("XDG_CACHE_HOME", os.path.expanduser("~/.cache")), "nim-chem-checks"
)


def build(program: str) -> str:
    """Compiles the Nim program `program` (a path from the repository root
    without `.nim`, e.g. "tools/drivers/smiprops") in release mode and
    returns the path of the executable."""
    executable = os.path.join(ROOT, program)
    source = executable + ".nim"
    command = ["nim", "c", "-d:release", "--hints:off", f"--path:{ROOT}/src"]
    subprocess.run(command + ["-o:" + executable, source], check=True)
    return executable


def default_smiles_file() -> str:
    from rdkit import RDConfig

    return os.path.join(RDConfig.RDDataDir, "NCI", "first_5K.smi")


def argument_parser(description: str) -> argparse.ArgumentParser:
    """A parser with the arguments every check takes: an optional SMILES
    file, --jobs and --no-cache."""
    parser = argparse.ArgumentParser(
        description=description.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="\n".join(description.splitlines()[1:]),
    )
    parser.add_argument(
        "smiles_file",
        nargs="?",
        default=None,
        help="SMILES file (default: RDKit's NCI first_5K.smi)",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=os.cpu_count() or 1,
        help="processes to use (default: all CPUs; 1 for meaningful timings)",
    )
    parser.add_argument(
        "--no-cache",
        action="store_true",
        help="recompute RDKit's results instead of reading them from the cache",
    )
    return parser


def smiles_file(args: argparse.Namespace) -> str:
    return args.smiles_file or default_smiles_file()


# ---------------------------------------------------------------------------
# Process pool


def memory_limit(processes: int) -> int:
    """Bytes of address space each of `processes` processes may use: three
    quarters of the machine's memory shared between them, and at least
    1 GiB (an RDKit worker needs about 0.5 GiB of address space), so that a
    runaway process fails with MemoryError rather than exhausting the
    machine."""
    total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    return max(total * 3 // 4 // max(processes, 1), 1 << 30)


def limit_memory(limit: int) -> None:
    """Caps this process's address space at `limit` bytes."""
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))


def _init_worker(limit: int) -> None:
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    limit_memory(limit)


def make_pool(jobs: int) -> multiprocessing.pool.Pool:
    """A process pool whose workers have RDKit's logging turned off and
    their memory capped (`memory_limit`). Use it as a context manager."""
    return multiprocessing.Pool(
        jobs, initializer=_init_worker, initargs=(memory_limit(jobs),)
    )


def parallel_map(
    pool: multiprocessing.pool.Pool,
    function: Callable[[Any], Any],
    items: Sequence[Any],
    chunksize: int = 8,
) -> list[Any]:
    """`function` applied to every item in the pool's processes, results in
    item order. `function` must be defined at the top level of a module and
    its items and results must pickle (SMILES strings rather than RDKit
    molecules)."""
    return list(pool.imap(function, items, chunksize=chunksize))


# ---------------------------------------------------------------------------
# Running our driver programs


def _run_batch(job: tuple[list[str], str, int]) -> tuple[str, float]:
    command, text, limit = job
    start = time.perf_counter()
    output = subprocess.run(
        command,
        input=text,
        capture_output=True,
        text=True,
        check=True,
        preexec_fn=lambda: limit_memory(limit),
    ).stdout
    return output, time.perf_counter() - start


def run_texts(
    command: list[str], texts: Sequence[str], jobs: int
) -> tuple[list[str], float]:
    """Runs `command` once per text (given on its standard input), `jobs`
    at a time, each with its memory capped (`memory_limit`). Returns the
    outputs in order and the summed run time."""
    limit = memory_limit(jobs)
    with ThreadPoolExecutor(max_workers=jobs) as executor:
        batches = [(command, text, limit) for text in texts]
        results = list(executor.map(_run_batch, batches))
    return [output for output, _ in results], sum(seconds for _, seconds in results)


def run_lines(
    command: list[str],
    lines: Sequence[str],
    jobs: int,
    batch_size: int = 200,
    header: bool = False,
) -> tuple[list[str], float]:
    """Runs `command` on `lines` in batches, `jobs` batches at a time, for a
    program that prints one output line per input line (after one header
    line, if `header`). Returns the output lines in order (with the header
    first, once) and the summed run time."""
    batches = [lines[k : k + batch_size] for k in range(0, len(lines), batch_size)]
    texts = ["\n".join(batch) + "\n" for batch in batches]
    outputs, seconds = run_texts(command, texts, jobs)
    result: list[str] = []
    for k, (batch, output) in enumerate(zip(batches, outputs)):
        output_lines = output.splitlines()
        if header:
            if k == 0:
                result.append(output_lines[0])
            output_lines = output_lines[1:]
        if len(output_lines) != len(batch):
            raise RuntimeError(
                f"{command[0]} gave {len(output_lines)} lines for {len(batch)} inputs"
            )
        result.extend(output_lines)
    return result, seconds


# ---------------------------------------------------------------------------
# Caching RDKit's results


def cached(
    name: str,
    function: Callable[[Any], Any],
    items: Sequence[Any],
    pool: multiprocessing.pool.Pool,
    use_cache: bool = True,
    chunksize: int = 8,
) -> list[Any]:
    """`parallel_map(pool, function, items)`, read from a cache file when
    the same `name`, items and RDKit version were computed before. Change
    `name` (e.g. add a version number) when `function` changes."""
    import rdkit

    key = hashlib.sha1(pickle.dumps(list(items))).hexdigest()[:16]
    path = os.path.join(CACHE_DIR, f"{name}-{rdkit.__version__}-{key}.pickle")
    if use_cache and os.path.exists(path):
        with open(path, "rb") as cache:
            return pickle.load(cache)
    results = parallel_map(pool, function, items, chunksize)
    os.makedirs(CACHE_DIR, exist_ok=True)
    temporary = path + f".{os.getpid()}"
    with open(temporary, "wb") as cache:
        pickle.dump(results, cache)
    os.replace(temporary, path)
    return results


def chunks(items: Sequence[Any], size: int) -> Iterable[Sequence[Any]]:
    for k in range(0, len(items), size):
        yield items[k : k + size]
