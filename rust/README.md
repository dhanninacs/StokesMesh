# stokesmesh

A program for finished OpenFOAM meshes and for STL surfaces. It needs no OpenFOAM installation and has no
dependencies.

```bash
cargo build --release
target/release/stokesmesh --help
```

```bash
stokesmesh quality  case --worst 5                     # 17 measures, and where each is worst
stokesmesh improve  case                               # move points where the mesh is bad, nowhere else
stokesmesh convert  case --hex-core --walls wall       # tetrahedra near walls, hexahedra inside
stokesmesh repeat   case --count 8 --turn 0,0,1 45     # eight copies about an axis, joined where they touch
stokesmesh export   case --cgns mesh.cgns
stokesmesh surface-leak part.stl --size 0.5 --inside 10,0,5
stokesmesh surface-wrap part.stl --size 0.5 --gap 2 -o closed.stl
```

Commands that change a case replace its mesh unless `-o` names another folder. Zones of faces and points are dropped
where the cells they belong to change.
