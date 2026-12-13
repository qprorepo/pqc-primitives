import argparse, glob, os, subprocess, sys, tempfile
import numpy as np
from PIL import Image


def raster(pdf, stem):
    subprocess.run(["pdftoppm", "-r", "60", "-png", pdf, stem], check=True)
    files = sorted(glob.glob(stem + "-*.png"))
    return [np.asarray(Image.open(f).convert("L"), float) for f in files]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--new", default="build/figures")
    ap.add_argument("--ref", default=".")
    ap.add_argument("--tol", type=float, default=0.5)
    ap.add_argument("--figs", nargs="*", default=[f"fig{n}" for n in range(8, 14)])
    a = ap.parse_args()
    bad = 0
    with tempfile.TemporaryDirectory() as tmp:
        for name in a.figs:
            new, ref = os.path.join(a.new, name + ".pdf"), os.path.join(a.ref, name + ".pdf")
            if not (os.path.exists(new) and os.path.exists(ref)):
                print(f"{name}: MISSING ({new if not os.path.exists(new) else ref})"); bad += 1; continue
            A, B = raster(ref, os.path.join(tmp, name + "_ref")), raster(new, os.path.join(tmp, name + "_new"))
            if len(A) != len(B) or any(x.shape != y.shape for x, y in zip(A, B)):
                print(f"{name}: DIFFERENT SIZE/PAGES"); bad += 1; continue
            d = max(float(np.abs(x - y).mean()) for x, y in zip(A, B))
            ok = d <= a.tol
            print(f"{name}: mean abs diff {d:.4f}  {'OK' if ok else 'DIFFERS'}")
            bad += (not ok)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
