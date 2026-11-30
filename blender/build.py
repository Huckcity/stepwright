#!/usr/bin/env python3
"""Package the Blender extension: copy platform wheels in and list them in the manifest.

usage: build.py WHEEL_DIR OUT_ZIP
"""
import glob, os, re, shutil, sys, zipfile
here = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(here, "stepwright_importer")
wheels = sorted(glob.glob(os.path.join(sys.argv[1], "stepwright-*.whl")))
if not wheels:
    sys.exit("no wheels found")
out = sys.argv[2]
manifest = open(os.path.join(src, "blender_manifest.toml")).read()
listed = ",\n  ".join('"./wheels/%s"' % os.path.basename(w) for w in wheels)
manifest = re.sub(r"wheels = \[\]", "wheels = [\n  %s\n]" % listed, manifest)
with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
    z.writestr("blender_manifest.toml", manifest)
    z.write(os.path.join(src, "__init__.py"), "__init__.py")
    z.write(os.path.join(src, "LICENSE"), "LICENSE")
    for w in wheels:
        z.write(w, "wheels/" + os.path.basename(w))
print("wrote", out, "with", len(wheels), "wheels")
