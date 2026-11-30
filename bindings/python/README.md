# stepwright (Python)

Read STEP (AP203/214/242) and IGES files and turn them into watertight triangle meshes, with no
OpenCascade dependency. Python bindings for the [stepwright](https://github.com/Huckcity/stepwright) Rust library.

```python
import stepwright
stepwright.convert("part.step", "part.stl", tolerance=0.01)   # mm

m = stepwright.load("assembly.step", relative=0.001)
print(m)                       # <stepwright.Model faces=... bodies=... instances=... triangles=...>
for inst in m.instances():     # world-placed bodies, millimetres
    print(inst["body"], inst["volume"], inst["watertight"])
bodies = m.bodies()            # meshes as packed float32/uint32 bytes
```
