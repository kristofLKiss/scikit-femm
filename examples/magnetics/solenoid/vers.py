import importlib.metadata as md

packages = [
    "numpy",
    "scipy",
    "matplotlib",
    "scikit-fem",
    "gmsh",
    "meshio",
    "fonttools",
    "Pillow",
]

for pkg in packages:
    try:
        print(f"{pkg:12s} {md.version(pkg)}")
    except md.PackageNotFoundError:
        print(f"{pkg:12s} NOT INSTALLED")
