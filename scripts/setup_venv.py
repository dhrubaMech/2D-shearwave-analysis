"""Creates the virtual environment used by the Makefile.

Installs uv if it is missing, lets uv install Python 3.12 if it is missing, creates the
virtual environment with it and installs requirements.txt into that environment.

Usage (called by "make setup-venv"):  python scripts/setup_venv.py <venv folder>

This is the only script that uses the bare-metal Python and uv. Every other make target
runs from the virtual environment.
"""
import os
import shutil
import subprocess
import sys

PYTHON_VERSION = "3.12"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WINDOWS = os.name == "nt"


def findUv():
    " uv on the PATH, or where the uv installer puts it (the PATH of this terminal may not have it yet) "
    found = shutil.which("uv")
    if found:
        return found
    exe = "uv.exe" if WINDOWS else "uv"
    for folder in (os.path.join(os.path.expanduser("~"), ".local", "bin"),
                   os.path.join(os.path.expanduser("~"), ".cargo", "bin")):
        candidate = os.path.join(folder, exe)
        if os.path.isfile(candidate):
            return candidate
    return None


def installUv():
    print("[ uv not found: installing it ]")
    if WINDOWS:
        subprocess.run(["powershell", "-ExecutionPolicy", "ByPass", "-c",
                        "irm https://astral.sh/uv/install.ps1 | iex"], check=True)
    else:
        subprocess.run("(curl -LsSf https://astral.sh/uv/install.sh || wget -qO- https://astral.sh/uv/install.sh) | sh",
                       shell=True, check=True)
    uv = findUv()
    if uv is None:
        sys.exit("uv was installed but cannot be found: open a new terminal and run make setup-venv again")
    return uv


def main():
    if len(sys.argv) != 2:
        sys.exit("usage: python scripts/setup_venv.py <venv folder>")
    venv = os.path.abspath(sys.argv[1])
    uv = findUv() or installUv()
    print(f"[ uv: {uv} ]")

    # creates the venv; uv downloads Python 3.12 when it is not installed
    subprocess.run([uv, "venv", "--python", PYTHON_VERSION, "--clear", venv], check=True)

    py = os.path.join(venv, "Scripts", "python.exe") if WINDOWS else os.path.join(venv, "bin", "python")
    subprocess.run([uv, "pip", "install", "--python", py, "-r", os.path.join(ROOT, "requirements.txt")], check=True)

    open(os.path.join(venv, ".ready"), "w").close()
    print(f"[ virtual environment ready: {venv} (Python {PYTHON_VERSION}) ]")


if __name__ == "__main__":
    main()
