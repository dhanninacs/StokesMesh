//! Every command and option of the program: what it takes, what it does, an example. `stokesmesh commands`, docs/COMMANDS.md
//! and the tests that hold them to the program itself are made from this.

/// An option: what it takes, what it is without it, and what more or less of it does to the mesh.
pub struct Knob {
    pub name: &'static str,
    pub takes: &'static str,
    pub otherwise: &'static str,
    pub does: &'static str,
}

pub struct Tool {
    pub name: &'static str,
    pub does: &'static str,
    pub example: &'static str,
    pub knobs: &'static [Knob],
}

const fn knob(name: &'static str, takes: &'static str, otherwise: &'static str, does: &'static str) -> Knob {
    Knob { name, takes, otherwise, does }
}

const CORES: Knob = knob("--cores", "whole number", "all", "threads; the mesh is the same");
const ANGLE: Knob = knob("--angle", "degrees", "30", "edges that turn by more are kept sharp; larger keeps fewer");
const WORST_ANGLE: Knob = knob("--non-orthogonality", "degrees", "65", "faces over it are repaired; checkMesh warns at 70");
const FINER: Knob = knob(
    "--finer",
    "place size, repeated",
    "none",
    "cells no larger than size in a box, ball, cylinder or cone, or near a solid: a wake behind a body. Give surface-remesh the same",
);
const WORST_SKEW: Knob = knob("--skewness", "number", "3.5", "faces over it are repaired; checkMesh fails at 4");

const LOW_QUALITY: Knob = knob("--orthogonal-quality", "number", "0.15", "cells under it are repaired; flow solvers ask for 0.1");
const WOUND: Knob = knob("--flatness", "number", "0.8", "net area of a face over that of its surface; faces that wind up and down further than this are repaired, 0 leaves them");
const JUMP: Knob = knob("--volume-ratio", "number", "50", "neighbours whose volumes differ more are repaired; flow solvers ask for 100 at most");
const PYRAMID: Knob = knob("--pyramid", "number", "0.01", "the smallest pyramid from a cell's middle to a face, as a share of the cell");
const TRIES: Knob = knob("--tries", "whole number", "none", "while cells miss what flow solvers ask for, up to so many more rounds, each kept only if it helps");
const MINUTES: Knob = knob("--minutes", "number", "2", "the longest one such round may take; it stops with what it has by then");
const AS_MADE: Knob = knob("--as-made", "", "off", "leave the repairs out");
const GMSH: Knob = knob("--gmsh", "program", "gmsh", "where Gmsh is, if not on the PATH or in a folder gmsh beside this program");
const FILLER: Knob = knob("--filler", "way", "automatic", "what makes the tetrahedra: gmsh, own (needs no Gmsh), or automatic: Gmsh, and our own where it is missing or fails");
const ABOUT: Knob = knob("--about", "x,y,z", "0,0,0", "the point that stays where it is");
const TURN: Knob = knob("--turn", "axis degrees", "not turned", "turned about this axis, 0,0,1 say, through --about");
const ONLY_IN: Knob = knob("--box", "low high", "everywhere", "only what has its middle in the box between these two corners");
const SURFACE: Knob = knob("--surface", "file", "needed", "the STL file");
const TOLERANCE: Knob = knob("--tolerance", "length", "a tenth of the shortest edge", "points nearer than this are one");

/// Every command.
pub const TOOLS: &[Tool] = &[
    Tool {
        name: "surface-check",
        does: "whether a surface can be meshed: closed, no crossings, no folds, no slivers",
        example: "stokesmesh surface-check part.stl",
        knobs: &[knob("--json", "file", "printed", "where the result goes")],
    },
    Tool {
        name: "surface-details",
        does: "what is small, sharp or loose on a surface, how large and where, and what takes it away",
        example: "stokesmesh surface-details part.stl --size 0.001 --json small.json",
        knobs: &[
            knob("--size", "length", "a hundredth of the part", "edges, walls and gaps below it are listed"),
            knob("--angle", "degrees", "20", "edges sharper than this are listed"),
            knob("--most", "whole number", "20", "places of each kind"),
            knob("--json", "file", "printed", "where the result goes"),
        ],
    },
    Tool {
        name: "surface-clean",
        does: "points merged, doubled triangles dropped, small holes closed and small pieces gone, each by size",
        example: "stokesmesh surface-clean part.stl -o clean.stl --merge 1e-5 --holes 0.02 --pieces 0.005",
        knobs: &[
            knob("--merge", "length", "off", "points nearer than this become one: closes cracks between faces"),
            knob("--holes", "length", "off", "openings up to this wide are closed; inlets are wider"),
            knob("--pieces", "length", "off", "pieces up to this large go: bolts, burrs, leftovers"),
            knob("--outer-only", "", "off", "pieces inside others go, for flow round the outside"),
        ],
    },
    Tool {
        name: "surface-wrap",
        does: "a closed surface round a leaky or overlapping one",
        example: "stokesmesh surface-wrap all.stl -o wrap.stl --size 0.6 --on car 0.01 --inside 3,3,0.4",
        knobs: &[
            knob("--size", "length", "needed", "triangles of the new surface; smaller follows the part closer"),
            knob("--on", "solid length", "none", "a smaller size round one solid, as a vehicle in a wind tunnel; repeat for more"),
            knob("--growth", "number", "0.3", "how fast the size grows away from those solids"),
            knob("--sheet", "solid length", "none", "this thickness for a solid without any, as a baffle; 2 to 3 times the size there; repeat for more"),
            knob("--gap", "length", "0", "openings up to this wide are covered"),
            knob("--inside", "x,y,z", "outside", "wrap from this place inside"),
            knob("--box", "low high", "everywhere", "only gaps in the box between these two corners are covered"),
        ],
    },
    Tool {
        name: "surface-pinch",
        does: "tiny steps, edges and slivers of the CAD model closed up",
        example: "stokesmesh surface-pinch even.stl -o even.stl --size 0.0005",
        knobs: &[knob("--size", "length", "needed", "the largest detail that goes"), ANGLE],
    },
    Tool {
        name: "surface-remesh",
        does: "even triangles, the surface mesh that fill starts from",
        example: "stokesmesh surface-remesh part.stl -o even.stl --length 0.01 --on blade 0.004",
        knobs: &[
            knob("--length", "length", "needed", "edges of the triangles: half of it makes 4 times the triangles, about 8 times the cells"),
            knob("--on", "solid length", "none", "another length on one solid; repeat for more"),
            FINER,
            knob("--growth", "number", "0.3", "how fast lengths grow away from a finer solid; smaller is smoother and makes more cells"),
            knob("--bend", "degrees", "off", "triangles get shorter where the surface turns by more than this along one"),
            knob("--shortest", "length", "a tenth of --length", "no edge is made shorter by --bend, --clearance or --across"),
            knob("--across", "number", "off", "at least so many triangles across a narrow flat face between two sharp edges, such as the edge of a thin part; 3 or 4 where flow meets it"),
            knob("--clearance", "number", "0.25", "how much of the room between two close walls a flat triangle on a curved one may cut off: triangles there get shorter until it is so; 0 leaves them long"),
            knob("--same-sides", "a,b", "none", "the two sides of one passage of many, each the other turned or moved: the same triangles on both, for a periodic pair"),
            knob("--quads", "", "off", "triangles in pairs as squares, for fill --with hexahedra; one length everywhere"),
            ANGLE,
            knob("--passes", "whole number", "6", "rounds of evening out"),
        ],
    },
    Tool {
        name: "fill",
        does: "the volume from the surface mesh, which stays as it is",
        example: "stokesmesh fill . --surface even.stl --with poly-hexcore --walls wall,blade --layers 8 --first 1e-4",
        knobs: &[
            knob(
                "--with",
                "tetrahedra | hexcore | polyhedra | poly-hexcore | hexahedra",
                "tetrahedra",
                "the cells: polyhedra and poly-hexcore are the most accurate at walls and the fewest",
            ),
            knob("--walls", "a,b", "none", "solids that are walls; layers grow from these"),
            knob("--walls-except", "a,b", "none", "instead of --walls: every solid is a wall but these, the inlets and outlets; with fill-bodies also whole bodies, which get no layers"),
            knob("--strict", "", "off", "stop, and make no mesh, where the layers of a wall would run out beside a solid that goes on just as flat"),
            knob("--layers", "whole number", "0", "thin cells on the walls"),
            knob("--first", "length", "needed with --layers", "height of the first layer"),
            knob("--ratio", "number", "1.2", "each layer over the one before; above 1.3 costs accuracy"),
            knob("--thickness", "length", "from --ratio", "height of all layers together"),
            knob("--layers-on", "a,b n h1 ratio", "none", "other layers on these walls, repeated: how many, height of the first, ratio"),
            knob("--bare", "a,b", "none", "walls without layers"),
            knob("--largest", "length", "4 triangles", "the largest cube inside"),
            knob("--growth", "number", "0.3", "how fast cubes grow away from the walls; smaller makes more cells"),
            knob("--rows", "number", "2", "other cells between the walls and the cubes; more is smoother"),
            FINER,
            knob("--square", "a,b", "none", "solids that make a box square to the axes round everything; cubes fill up to its sides, but for the ground round a body that stands on one"),
            knob("--same-sides", "a,b", "none", "sides made alike by surface-remesh stay so, layers and all; then pair-sides --patches a,b"),
            AS_MADE,
            TRIES,
            MINUTES,
            knob("--yes", "", "off", "keep the mesh without asking; in a script or a log there is no question anyway"),
            WORST_ANGLE,
            WORST_SKEW,
            CORES,
            SURFACE,
            knob("--symmetry", "a,b", "none", "solids that become symmetry planes"),
            knob("--only-surface", "", "off", "write the surface mesh alone, to look at in ParaView"),
            knob("--cover", "name", "cover", "the name for openings that surface-wrap covered; they become a wall"),
            LOW_QUALITY,
            JUMP,
            WOUND,
            PYRAMID,
            FILLER,
            GMSH,
        ],
    },
    Tool {
        name: "insert",
        does: "a body meshed by itself put into another mesh, as often and wherever you like, without meshing it again",
        example: "stokesmesh insert . --mesh ../valve --outer shell --by 0.4,0,0 --turn 0,0,1 30 --zone valve",
        knobs: &[
            knob("--mesh", "case", "needed", "the body's own mesh, with a small volume round it"),
            knob("--outer", "a", "needed", "the patch that is the whole outside of that volume; it goes away"),
            knob("--by", "x,y,z", "not moved", "where it goes"),
            TURN,
            knob("--zone", "name", "none", "a cell zone of the body's cells"),
            knob("--room", "number", "1", "the gap between the two, in cells"),
            knob("--region", "", "off", "--mesh is a region of this case"),
            ABOUT,
            AS_MADE,
            WORST_ANGLE,
            WORST_SKEW,
            LOW_QUALITY,
            JUMP,
            WOUND,
            PYRAMID,
            FILLER,
            GMSH,
        ],
    },
    Tool {
        name: "multiply",
        does: "every cell split at its corners, a cube into eight: a very large mesh, or a finer one to compare with",
        example: "stokesmesh multiply . -o ../fine --levels 1 --check",
        knobs: &[
            knob("--levels", "whole number", "1", "how many times over; each makes about eight times the cells"),
            knob("--check", "", "off", "check every piece, and that the pieces of a decomposed mesh fit"),
            knob("--dry", "", "off", "make and check, and write nothing"),
            knob("--as-made", "", "off", "without the repairs where the first mesh's cells are not convex"),
            knob("--ascii", "", "off", "text instead of OpenFOAM's binary format, three times the size"),
            knob("--labels", "32 or 64", "32", "how long whole numbers are in the binary format: as OpenFOAM was built"),
        ],
    },
    Tool {
        name: "fill-bodies",
        does: "several bodies that touch, with the same faces on both sides of the walls between them. Takes the options of \
               surface-remesh and of fill as well; a solid of one body only is body/solid",
        example: "stokesmesh fill-bodies . --regions water,metal --length 0.01 --with poly-hexcore --walls water/metal --layers 5 --first 2e-4",
        knobs: &[
            knob("--regions", "a,b,c", "needed", "the bodies, from constant/geometry/body_<name>.stl"),
            knob("--length", "length", "needed", "edges of the triangles"),
            knob("--on", "solid length", "none", "another length on one solid; repeat for more"),
        ],
    },
    Tool {
        name: "check",
        does: "what checkMesh checks and what a flow solver's own check looks at, on all cores",
        example: "stokesmesh check .",
        knobs: &[
            knob("--regions-apart", "", "off", "faces between two regions are walls"),
            knob("--checkmesh-only", "", "off", "leave out what flow solvers ask for beyond checkMesh"),
            knob("--non-orthogonality", "degrees", "70", "faces over it are counted"),
            knob("--skewness", "number", "4", "faces over it fail"),
            CORES,
            knob("--times", "", "off", "how long each part of the check took"),
        ],
    },
    Tool {
        name: "advise",
        does: "what is wrong with a mesh, where, and what to try; read it after every mesh",
        example: "stokesmesh advise . --json",
        knobs: &[knob("--json", "", "lines to read", "as JSON")],
    },
    Tool {
        name: "layers-seen",
        does: "how many layers each wall has, how high the first is, and on how much of the wall",
        example: "stokesmesh layers-seen .",
        knobs: &[knob("--json", "", "lines to read", "as JSON")],
    },
    Tool {
        name: "quality",
        does: "17 measures, their spread, where each is worst, and how many miss what flow solvers ask for",
        example: "stokesmesh quality . --worst 10 --json quality.json",
        knobs: &[knob("--worst", "whole number", "5", "places for each"), knob("--json", "file", "printed", "where it goes")],
    },
    Tool {
        name: "improve",
        does: "points moved until no face is over the limits",
        example: "stokesmesh improve . --whole --rounds 5",
        knobs: &[
            WORST_ANGLE,
            WORST_SKEW,
            TRIES,
            MINUTES,
            knob("--ask", "", "off", "ask at the terminal after each round: keep it, improve it, or go back; the meshers do this when they are done"),
            knob("--passes", "whole number", "20", "rounds; it stops by itself when nothing helps any more"),
            knob("--hold-boundary", "", "off", "points on the walls stay where they are"),
            knob("--join", "", "off", "cells that stay turned over or skewed go into a neighbour or are divided"),
            knob("--whole", "", "off", "not only the faults: angles, skewness, bent faces and jumps in size all get smaller"),
            knob("--weights", "four numbers", "1,1,1,1", "with --whole, what each of these counts for: angle, skewness, bent faces, jumps in size"),
            knob("--rounds", "whole number", "5", "with --whole, how often every point has its turn"),
            knob("--small", "share", "off", "first take out edges and cells smaller than this share of those next to them, 0.2 say"),
            knob("--walls-too", "", "off", "with --whole and --small, layers may change too, and with --whole points slide along the walls"),
            LOW_QUALITY,
            JUMP,
            WOUND,
            PYRAMID,
            CORES,
        ],
    },
    Tool {
        name: "refill",
        does: "one bad pocket taken out and filled again",
        example: "stokesmesh refill . --around 0.12,0.03,0 --radius 0.004",
        knobs: &[
            knob("--around", "x,y,z", "needed", "its middle: a place that advise names"),
            knob("--radius", "length", "needed", "three or four cells"),
        ],
    },
    Tool {
        name: "merge-cells",
        does: "one bad cell made part of its best neighbour",
        example: "stokesmesh merge-cells . --near 0.12,0.03,0",
        knobs: &[knob("--near", "x,y,z", "a list of numbers", "its place, as advise and quality give it")],
    },
    Tool {
        name: "merge-points",
        does: "a point brought together with the closest one it has an edge to: a short edge goes",
        example: "stokesmesh merge-points . --near 0.12,0.03,0",
        knobs: &[knob("--near", "x,y,z", "two numbers", "the place of the point")],
    },
    Tool {
        name: "move-point",
        does: "one point moved; refused where a face would turn the wrong way",
        example: "stokesmesh move-point . --near 0.12,0.03,0 --by 0,0,1e-4",
        knobs: &[
            knob("--near", "x,y,z", "a number", "the place of the point"),
            knob("--by", "x,y,z", "none", "how far"),
            knob("--to", "x,y,z", "none", "or the new place"),
        ],
    },
    Tool {
        name: "morph",
        does: "a whole patch moved, turned or scaled, and the cells around it with it: a new shape without a new mesh",
        example: "stokesmesh morph . --patch flap --turn 0,1,0 5 --about 0.8,0,0",
        knobs: &[
            knob("--patch", "name", "needed", "the patch that moves"),
            knob("--by", "x,y,z", "none", "how far; a few cells at a time keeps the quality"),
            knob("--scale", "number or x,y,z", "1", "larger or smaller, from --about"),
            TURN,
            ABOUT,
            knob("--hold", "a,b", "patches not touching it", "patches that stay where they are"),
        ],
    },
    Tool {
        name: "split-patch",
        does: "part of a patch given another name, or a patch divided at its edges",
        example: "stokesmesh split-patch . --patch wall --box 0,0,0 0.1,1,1 --name heater",
        knobs: &[
            knob("--box", "low high", "none", "faces with their middle in it go to --name, a new patch or one that is there"),
            knob("--angle", "degrees", "none", "divided where faces turn by more than this"),
            knob("--patch", "name", "needed", "the patch"),
            knob("--name", "name", "needed with --box", "the patch that they go to"),
        ],
    },
    Tool {
        name: "fit-check",
        does: "whether the mesh follows the part's sharp edges, and where it does not",
        example: "stokesmesh fit-check . --surface part.stl --within 0.1",
        knobs: &[
            SURFACE,
            ANGLE,
            knob("--within", "number", "0.1", "as near as this counts, as a share of the cell there"),
            knob("--stop", "", "off", "end with an error if an edge is missed, for scripts"),
        ],
    },
    Tool {
        name: "commands",
        does: "every command and option, what each does and an example",
        example: "stokesmesh commands fill",
        knobs: &[
            knob("--json", "", "lines to read", "as JSON, for programs"),
            knob("--markdown", "", "lines to read", "as the page docs/COMMANDS.md"),
        ],
    },
    Tool {
        name: "convert",
        does: "cells turned into other shapes; say which with one of these",
        example: "stokesmesh convert . --hex-core --walls wall --rows 3",
        knobs: &[
            knob("--standard-shapes", "", "off", "polyhedra are divided until only tetrahedra, pyramids, prisms and hexahedra are left, for solvers without polyhedra"),
            knob("--hex-core", "", "off", "hexahedra inside, tetrahedra near the --walls"),
            knob("--walls", "a,b", "needed with --hex-core", "the walls"),
            knob("--rows", "whole number", "3", "with --hex-core, rows of tetrahedra beside the walls"),
            knob("--layers", "whole number", "0", "with --hex-core, layers that stay as they are"),
            knob("--tetrahedra", "", "off", "tetrahedra only"),
            knob("--all-hex", "", "off", "every cell divided into hexahedra: many more, and more skewed"),
        ],
    },
    Tool {
        name: "keep",
        does: "part of the mesh, the rest gone",
        example: "stokesmesh keep . --box 0,0,0 0.5,1,1 -o ../half",
        knobs: &[
            knob("--cell-zone", "name", "none", "the cells of this zone"),
            knob("--box", "low high", "none", "or those with their middle in the box between these two corners"),
            knob("--patch", "name", "cut", "the patch for the faces laid open"),
        ],
    },
    Tool {
        name: "sweep-prepare",
        does: "first step of a swept mesh: finds the direction and writes the outline as a ribbon for cartesian2DMesh",
        example: "stokesmesh sweep-prepare duct.stl -o ribbon.stl --size 0.005",
        knobs: &[
            knob("--size", "length", "needed", "edges along the outline"),
            knob("--direction", "x,y,z", "found", "the way to sweep"),
            knob("--thin", "", "off", "along the shortest side, for a plate"),
        ],
    },
    Tool {
        name: "blocks",
        does: "structured hexahedra, for a body square to three directions or one outline carried through",
        example: "stokesmesh blocks . --surface duct.stl --size 0.01 --first 5e-4 --walls wall",
        knobs: &[
            SURFACE,
            knob("--size", "length", "needed", "the cells"),
            knob("--first", "length", "even cells", "height of the first cell at the walls"),
            knob("--ratio", "number", "1.2", "each cell over the one before, from the walls"),
            knob("--along", "length", "--size", "cells along the length"),
            knob("--walls", "a,b", "none", "solids that are walls"),
            knob("--symmetry", "a,b", "none", "solids that become symmetry planes"),
            knob("--zones", "name=b.stl,...", "none", "a cell zone inside each of these closed surfaces"),
            knob("--most", "whole number", "50000000", "stop if there would be more cells than this"),
        ],
    },
    Tool {
        name: "sweep-finish",
        does: "last step of a swept mesh: the 2D mesh carried through the body",
        example: "stokesmesh sweep-finish . --surface duct.stl --layers 40 --walls wall",
        knobs: &[
            SURFACE,
            knob("--layers", "whole number", "needed, or --size", "cells along the sweep"),
            knob("--size", "length", "needed, or --layers", "how long they are"),
            knob("--ratio", "number", "1", "each over the one before"),
            knob("--both-ends", "", "off", "with --ratio, short at both ends"),
            knob("--walls", "a,b", "none", "solids that are walls"),
            knob("--flat", "name", "off", "with --layers 1, both ends as one empty patch, for a run in 2D"),
        ],
    },
    Tool {
        name: "move",
        does: "the whole mesh scaled, turned, mirrored and moved, in that order",
        example: "stokesmesh move . --scale 0.001",
        knobs: &[
            knob("--scale", "number or x,y,z", "1", "0.001 for millimetres to metres"),
            TURN,
            knob("--mirror", "x,y,z", "none", "mirrored on the plane with this normal, through --about"),
            ABOUT,
            knob("--by", "x,y,z", "not moved", "how far"),
        ],
    },
    Tool {
        name: "repeat",
        does: "copies of the mesh side by side, joined where they touch",
        example: "stokesmesh repeat . --count 6 --turn 0,0,1 60",
        knobs: &[
            knob("--count", "whole number", "needed", "how many, with the first"),
            knob("--by", "x,y,z", "none", "from one to the next"),
            knob("--turn", "axis degrees", "none", "or turned from one to the next, through --about"),
            ABOUT,
            TOLERANCE,
        ],
    },
    Tool {
        name: "reflect",
        does: "the mesh and its mirror image as one",
        example: "stokesmesh reflect . --normal 0,1,0",
        knobs: &[
            knob("--normal", "x,y,z", "needed", "of the plane of symmetry"),
            ABOUT,
            TOLERANCE,
        ],
    },
    Tool {
        name: "join",
        does: "this mesh and others as one, where their faces match",
        example: "stokesmesh join . ../second ../third -o ../whole",
        knobs: &[
            TOLERANCE,
        ],
    },
    Tool {
        name: "extrude",
        does: "new cells on top of a patch: a longer inlet, a plate on a wall",
        example: "stokesmesh extrude . --patch outlet --thickness 0.5 --layers 20 --ratio 1.1",
        knobs: &[
            knob("--patch", "name", "needed", "the patch, which ends up on the far side"),
            knob("--thickness", "length", "needed", "of all the new cells together"),
            knob("--layers", "whole number", "1", "how many cells"),
            knob("--ratio", "number", "1", "each over the one before"),
            knob("--along", "x,y,z", "square to the patch", "one direction for all of it"),
        ],
    },
    Tool {
        name: "region-start",
        does: "for bodies meshed one at a time: a body's meshDict becomes the case's",
        example: "stokesmesh region-start . --name metal",
        knobs: &[
            knob("--name", "name", "needed", "system/<name>/meshDict becomes system/meshDict"),
        ],
    },
    Tool {
        name: "region-store",
        does: "the mesh just made put away as a body's",
        example: "stokesmesh region-store . --name metal",
        knobs: &[
            knob("--name", "name", "needed", "constant/polyMesh becomes constant/<name>/polyMesh"),
        ],
    },
    Tool {
        name: "bodies",
        does: "several bodies meshed at the same time, instead of region-start, a mesher and region-store for each",
        example: "stokesmesh bodies . --body water cartesianMesh --body metal tetMesh --improve 65 3.5",
        knobs: &[
            knob("--body", "name mesher", "needed", "a body, and the program that meshes it; repeat for more"),
            knob("--cores", "whole number", "1", "cores for each of them"),
            knob("--mark", "degrees", "off", "mark sharp edges first, with surfaceFeatureEdges"),
            knob("--improve", "degrees skewness", "off", "then improve each mesh to these limits"),
        ],
    },
    Tool {
        name: "couple",
        does: "bodies meshed one at a time joined, whether or not their faces match",
        example: "stokesmesh couple . --regions water,metal",
        knobs: &[
            knob("--regions", "a,b,c", "needed", "the bodies; they meet at patches named a_to_b and b_to_a"),
        ],
    },
    Tool {
        name: "share",
        does: "one mesh of a flow and its solids cut apart along the walls between them, with the same faces on both sides",
        example: "stokesmesh share . --regions water,metal",
        knobs: &[
            knob("--regions", "a,b,c", "needed", "the bodies, from constant/geometry/body_<name>.stl; the last needs none"),
            ANGLE,
            WORST_ANGLE,
            WORST_SKEW,
            LOW_QUALITY,
            JUMP,
            WOUND,
            PYRAMID,
        ],
    },
    Tool {
        name: "layers-start",
        does: "a body's mesh taken out, for generateBoundaryLayers to grow layers in",
        example: "stokesmesh layers-start . --name water",
        knobs: &[
            knob("--name", "name", "needed", "the body"),
        ],
    },
    Tool {
        name: "layers-finish",
        does: "and put back with its layers; the walls it shares stay as they were. Then couple again",
        example: "stokesmesh layers-finish . --name water",
        knobs: &[
            knob("--name", "name", "needed", "the body"),
            WORST_ANGLE,
            WORST_SKEW,
            LOW_QUALITY,
            JUMP,
            WOUND,
            PYRAMID,
        ],
    },
    Tool {
        name: "merge-patches",
        does: "several patches made one",
        example: "stokesmesh merge-patches . wall1,wall2,wall3 --into walls",
        knobs: &[
            knob("--into", "name", "needed", "its name"),
        ],
    },
    Tool {
        name: "rename-patch",
        does: "another name for a patch",
        example: "stokesmesh rename-patch . patch0 inlet",
        knobs: &[],
    },
    Tool {
        name: "patch-type",
        does: "another type for a patch: wall, patch, symmetry, empty",
        example: "stokesmesh patch-type . blade wall",
        knobs: &[],
    },
    Tool {
        name: "pair-sides",
        does: "two sides made a periodic pair (cyclic): what leaves by one comes in by the other",
        example: "stokesmesh pair-sides . --patches side_a,side_b",
        knobs: &[
            knob("--patches", "a,b", "needed", "the two; one has to be the other turned or moved"),
        ],
    },
    Tool {
        name: "zone-from-plane",
        does: "the faces that lie in a plane as a face zone, for a fan or a porous jump",
        example: "stokesmesh zone-from-plane . --name fan --point 0.5,0,0 --normal 1,0,0",
        knobs: &[
            knob("--name", "name", "needed", "the zone"),
            knob("--point", "x,y,z", "needed", "on the plane"),
            knob("--normal", "x,y,z", "needed", "of the plane"),
            ONLY_IN,
        ],
    },
    Tool {
        name: "zone-from-patch",
        does: "the faces of a patch as a face zone",
        example: "stokesmesh zone-from-patch . --patch outlet --name outletFaces",
        knobs: &[
            knob("--patch", "name", "needed", "the patch"),
            knob("--name", "name", "needed", "the zone"),
        ],
    },
    Tool {
        name: "cut-plane",
        does: "cells cut in two by a plane, so that faces lie on it",
        example: "stokesmesh cut-plane . --point 0.5,0,0 --normal 1,0,0 --name middle",
        knobs: &[
            knob("--point", "x,y,z", "needed", "on the plane"),
            knob("--normal", "x,y,z", "needed", "of the plane"),
            ONLY_IN,
            knob("--name", "name", "plane", "the face zone they go to"),
            knob("--wall", "patch", "none", "or a wall of no thickness in this patch"),
        ],
    },
    Tool {
        name: "open-faces",
        does: "a face zone made a wall of no thickness",
        example: "stokesmesh open-faces . --zone baffle --patches front,back",
        knobs: &[
            knob("--zone", "name", "needed", "the face zone"),
            knob("--patches", "a,b", "the zone's name", "the patches for its two sides"),
            knob("--type", "type", "wall", "of these patches"),
            knob("--apart", "", "off", "the two sides get points of their own, but for where the wall ends inside the mesh"),
        ],
    },
    Tool {
        name: "surface-orient",
        does: "all triangles facing the right way",
        example: "stokesmesh surface-orient part.stl -o part.stl",
        knobs: &[],
    },
    Tool {
        name: "surface-leak",
        does: "the widest way out of a surface that should be closed, and how wide it is",
        example: "stokesmesh surface-leak part.stl --size 0.005 --inside 0,0,0.1",
        knobs: &[
            knob("--size", "length", "needed", "of the grid it looks on; narrower leaks are not seen"),
            knob("--inside", "x,y,z", "needed", "a place that should be shut in"),
            knob("--gap", "length", "20 times --size", "the widest that is measured"),
            knob("--json", "file", "printed", "where the result goes"),
        ],
    },
    Tool {
        name: "surface-align",
        does: "turned so that a flat patch faces along an axis: cells of cartesianMesh then lie along it",
        example: "stokesmesh surface-align part.stl -o aligned.stl --patch floor",
        knobs: &[
            knob("--patch", "name", "needed", "the flat patch"),
        ],
    },
    Tool {
        name: "align-back",
        does: "the mesh of a surface from surface-align turned to where the part was",
        example: "stokesmesh align-back . --surface aligned.stl",
        knobs: &[
            knob("--surface", "file", "needed", "what surface-align wrote"),
        ],
    },
    Tool {
        name: "surface-thicken",
        does: "a sheet made a plate, half to each side",
        example: "stokesmesh surface-thicken sheet.stl -o plate.stl --thickness 0.002",
        knobs: &[
            knob("--thickness", "length", "needed", "how thick"),
        ],
    },
    Tool {
        name: "export",
        does: "the mesh for other programs",
        example: "stokesmesh export . --fluent mesh.msh",
        knobs: &[
            knob("--su2", "file", "off", "for SU2"),
            knob("--fluent", "file", "off", "as an ASCII .msh file: every cell zone by its name, and coupled walls round the solid ones"),
            knob("--solids", "a,b", "those called solid or metal", "cell zones that are solid, for --fluent and --cgns"),
            knob("--cgns", "file", "off", "as CGNS, for ParaView and others: every cell zone by its name"),
        ],
    },
];
