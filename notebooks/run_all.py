"""Run notebooks without Jupyter, writing ../data/ and ../figures/. Names are paths from this folder, without .ipynb.

    python3 run_all.py                                        # the quick ones (about 10 s)
    python3 run_all.py taas_32band/taas_shg taas_32band/taas_shg_terms    # the SHG notebooks, about an hour each at N = 24

With nbclient installed the notebooks are saved with their outputs; otherwise the code cells run in one process.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["taas_32band/taas_bands", "taas_32band/taas_converged_results", "weyl_4band/weyl4_shift_relation"]


def code_cells(path):
    nb = json.load(open(path))
    return ["".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code"]


def run_plain(name):
    import matplotlib
    matplotlib.use("Agg")
    folder, path = os.path.dirname(os.path.join(HERE, name)), os.path.join(HERE, name + ".ipynb")
    os.chdir(folder)
    ns = {"__name__": "__main__"}
    for src in code_cells(path):
        if src.strip().startswith("%run "):
            engine = src.strip().split()[1]
            for s in code_cells(engine):
                exec(compile(s, engine, "exec"), ns)
            continue
        src = src.replace("plt.show()", "plt.close('all')")
        exec(compile(src, os.path.basename(path), "exec"), ns)


def run_nbclient(name):
    import nbformat
    from nbclient import NotebookClient
    path = os.path.join(HERE, name + ".ipynb")
    nb = nbformat.read(path, as_version=4)
    NotebookClient(nb, timeout=None, kernel_name="python3", resources={"metadata": {"path": os.path.dirname(path)}}).execute()
    nbformat.write(nb, path)


if __name__ == "__main__":
    names = sys.argv[1:] or ORDER
    try:
        import nbclient  # noqa: F401
        runner = run_nbclient
    except ImportError:
        runner = run_plain
    for name in names:
        t0 = time.time()
        print(f"{name}.ipynb ...", flush=True)
        runner(name)
        print(f"{name}.ipynb done in {time.time() - t0:.0f} s", flush=True)
