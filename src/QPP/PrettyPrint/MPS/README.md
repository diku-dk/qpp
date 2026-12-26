# QPP.PrettyPrint.MPS

TikZ diagrams of matrix product states. The module draws a list of site
matrices, or a state as the MPS semantics stores it, in three ways on one
grid:

- as a **tensor diagram**: a node for each site and a line for each index;
- as a tensor diagram **with the canonical form** of a stored state: which
  sites are isometries, and where the orthogonality center is;
- as a **weighted finite automaton unrolled over the bit string**: a column
  of automaton states at each bond, and an arrow for each nonzero entry of a
  site matrix.

Each printer returns a `String` that holds one `tikzpicture`. Write it to a
file and read it with `\input` in a document that loads `latex/qpp-tikz.sty`.

Four sites of a GHZ state as an automaton, above the tensor diagram of the
same sites, with a cut at bond 2:

```
              b0            b1      ┊     b2            b3
                    All 0           ┊
   Fresh  ┌──0:1/√2──>o──────0─────>o──────0─────>o─────0─────┐
    ──>o──┤                         ┊                         ├>(o)
          └──1:1/√2──>o──────1─────>o──────1─────>o─────1─────┘
                    All 1           ┊
                                    ┊
              A0 ────2───── A1 ──2──┊──── A2 ────2───── A3
               │             │      ┊      │             │
              b0            b1      ┊     b2            b3
```

This and the other drawings in this file are sketches typed as text.
[Examples, gallery and tests](#examples-gallery-and-tests) says how to build
the real ones.

## A first diagram

```haskell
import QPP
import qualified QPP.Semantics.MPS as MPS
import Numeric.LinearAlgebra ((><))

-- A GHZ state on four qubits, as the MPS semantics computes and stores it.
ghz :: QOp
ghz = (Id 2 ⊗ C X) ∘ (I ⊗ C X ⊗ I) ∘ (C X ⊗ Id 2) ∘ (H ⊗ Id 3)

state :: MPS.MPS
state = MPS.apply (MPS.evalOp ghz) (MPS.ket [0,0,0,0])

-- The same state as site matrices written down by hand. `MPS.Site a0 a1`
-- holds the matrix of bit 0 and the matrix of bit 1.
sites :: [MPS.Site]
sites = [first, middle, middle, final]
  where
    h      = 1 / sqrt 2
    first  = MPS.Site ((2><1) [h,0])     ((2><1) [0,h])
    middle = MPS.Site ((2><2) [1,0,0,0]) ((2><2) [0,0,0,1])
    final  = MPS.Site ((1><2) [1,0])     ((1><2) [0,1])

main :: IO ()
main = do
  writeFile "stored.tex"   (MPS.showTikZMPS state)
  writeFile "sites.tex"    (MPS.showTikZSites sites)
  writeFile "unrolled.tex" (MPS.showTikZRows [2]
    [ MPS.Automaton [["Fresh"], ["All 0", "All 1"]] sites
    , MPS.Sites "A" sites ])
```

```latex
\documentclass{article}
\usepackage{qpp-tikz}   % latex/qpp-tikz.sty, copied beside the document
\begin{document}
\input{unrolled.tex}
\end{document}
```

`unrolled.tex` is the drawing sketched above. The style file also serves the
operator trees of `QPP.PrettyPrint.TikZ`, so it loads Forest.

Import the printers through `QPP.Semantics.MPS`, as here. The umbrella module
`QPP` does not export them: they draw the representation of one backend.

## Functions

| Function | Type | Draws |
|---|---|---|
| `showTikZSites` | `[Site] -> String` | the sites as a tensor diagram, named `A` |
| `showTikZMPS` | `MPS -> String` | a stored state with its canonical form |
| `showTikZAutomaton` | `[Site] -> String` | the sites as an unrolled automaton, without names |
| `showTikZRows` | `[Int] -> [DiagramRow] -> String` | rows from top to bottom on one grid, with a cut at each of the given bonds |
| `texNumber` | `ComplexT -> String` | a number as LaTeX math, as on the arrows of an automaton |

The first three are `showTikZRows []` with one row. `texNumber` is exported
by `QPP.PrettyPrint.MPS` only.

## The grid

Site `j` stands at the horizontal position `j`. Bond `k` is the bond between
sites `k-1` and `k`, at `k - 1/2`, so bond 0 is the open bond before the
first site and bond `n` the open bond after the last of `n` sites. `D_k` is
its dimension: the number of columns of the matrices of site `k` and the
number of rows of those of site `k-1`.

Every row is drawn on this grid, so what stands above one another belongs
together: the automaton states of bond `k` stand above the bond `k` of a
chain.

## The three kinds of row

```haskell
data DiagramRow
  = Automaton [[String]] [Site]
  | Sites String [Site]
  | Stored MPS
```

### `Sites name sites`: a tensor diagram

```
   A0 ────2──── A1 ────2──── A2 ────2──── A3
    │            │            │            │
   b0           b1           b2           b3
```

- A node is a site. Site `j` is labelled `name_j`; `name` is LaTeX math.
- A line between two nodes is a bond, with its dimension beside it. **A bond
  of dimension 1 is not drawn**, so a product state is a row of separate
  nodes.
- The line downwards is the physical leg of the site, named after its bit
  `b_j`.
- The open bonds at the two ends are drawn like the others when their
  dimension is not 1. A single site from the middle of a chain keeps a bond
  on each side.

The drawing depends on the shapes of the matrices and not on their entries.

### `Stored state`: a state of the MPS semantics

A GHZ state on four qubits, and `qft 4` applied to a basis state:

```
   ◑ ──2── ◑ ──2── ◑ ──2── ●            ◑       ◑       ◑       ●
   b0      b1      b2      b3           b3      b2      b1      b0
```

The row draws the fields of an `MPS` value.

- **Canonical form** (`center_site`). The filled node is the orthogonality
  center. A half-filled node is an isometry, and its filled half faces the
  center. A site left of the center is a left isometry, `A₀†A₀ + A₁†A₁ = I`,
  and a site right of it a right isometry, `A₀A₀† + A₁A₁† = I`. In the
  diagram's terms: contract a half-filled node with its conjugate over the
  indices of its open half, and the identity is left on the bond of its
  filled half.
- **Order of the qubits** (`phys2log`). Each leg is named after the bit of
  the logical qubit that its site holds. `Permute` changes the wire maps of a
  state and none of its sites, so it shows as reordered names: `qft 4` ends
  with the reversal of its qubits, and the legs read `b3 b2 b1 b0`.
- **Scalar** (`scalar`). A scalar other than 1 is a small node of its own,
  without legs, to the left of the chain. A state of no qubits is its scalar
  alone.

The nodes carry no names. The second sketch has no bonds, because the
Fourier transform of a basis state is a product state.

### `Automaton names sites`: the sites as an unrolled automaton

```
              b0            b1            b2            b3
            1/√2    All 0
   Fresh  ┌────0─────>o──────0─────>o──────0─────>o─────0─────┐
    ──>o──┤                                                   ├>(o)
          └────1─────>o──────1─────>o──────1─────>o─────1─────┘
            1/√2    All 1
```

The same site matrices, read as a finite automaton whose steps carry
numbers.

- Bond `k` has a column of `D_k` automaton states, one for each index of the
  bond, with index 0 at the top.
- For each nonzero entry `(r, c)` of the matrix of bit `b` at site `j`, an
  arrow leads from state `c` of bond `j` to state `r` of bond `j+1`: the
  columns of a site matrix are the old states and its rows the new ones. The
  bit `b` is the label on the arrow, and the entry is the weight of the
  arrow. A weight other than 1 is a second label beside the arrow, in the
  weight color, on the side away from the axis of the row. A digit on an
  arrow is therefore always a bit, and an arrow without a second label has
  the weight 1. When both bits lead from one state to the same state, the
  two arrows bend apart, bit 0 above, and each weight is on the outer side
  of its arrow.
- A single state at the left end has an arrow into it: the start state. A
  single state at the right end is drawn with a double outline: the
  accepting state.
- The bits `b_j` stand above the row, each over its site.

**The amplitude of a bit string is the sum, over the paths that read it, of
the products of the numbers along each path.** In the sketch the strings
0000 and 1111 have one path each, with the product `1/√2`, and every other
string has none.

`names` gives LaTeX text for the automaton states: its `k`th list names the
states of bond `k`, from index 0. The list may be shorter than the chain,
and an empty string leaves a state bare.

The sites may be any sites, also those of a stored state:
`MPS.showTikZAutomaton (V.toList (MPS.sites state))`. For the GHZ state above
this gives the same states and arrows with other numbers on them. QPP stores
the state in canonical form: the factor `1/√2` then stands on the arrows of
the last site, and some numbers carry a sign that the singular value
decompositions chose.

`Sites` and `Automaton` know only the list of sites. They name bit `j` after
its position, and know nothing of the scalar or of the order of the qubits
of a stored state. Only `Stored` draws those.

### Stacked rows and cuts

`showTikZRows cuts rows` draws the rows from top to bottom on the same grid.
A cut is a dotted vertical line at a bond, through all rows. At bond `k` it
passes through the automaton states of that bond and crosses the bond of a
chain, so it crosses as many automaton states as the bond has dimensions.
The dimension beside a cut bond moves off the middle of the bond, out of the
way of the line.

Rows may have different numbers of sites. A cut is drawn wherever it is
asked for; the printer does not check that the bond exists.

## In the LaTeX document

The printer places everything on the grid and names a style for each mark.
It sets no color, line width or font. The styles are in `latex/qpp-tikz.sty`,
and the document can change them with `/.append style`.

| Style | Mark | Default |
|---|---|---|
| `qpp/tn/picture` | the picture | one site per `x=20mm`; `y=10mm` |
| `qpp/tn/site` | a site of a `Sites` row | pale blue disc |
| `qpp/tn/left isometry` | a site left of the center | disc, right half filled |
| `qpp/tn/right isometry` | a site right of the center | disc, left half filled |
| `qpp/tn/center` | the orthogonality center | filled disc |
| `qpp/tn/scalar` | the scalar of a stored state | small rounded box |
| `qpp/tn/bond`, `qpp/tn/leg` | a bond, a physical leg | lines |
| `qpp/tn/dimension` | the dimension beside a bond | small, gray |
| `qpp/tn/index` | the name of a bit | small, blue |
| `qpp/tn/cut` | a cut | dotted, amber |
| `qpp/au/state` | an automaton state | small circle |
| `qpp/au/accepting` | added for the accepting state | double outline |
| `qpp/au/step`, `qpp/au/start` | an arrow, the arrow into the start state | arrows |
| `qpp/au/bit` | the bit of an arrow, on the arrow | small, on a white ground |
| `qpp/au/near source`, `qpp/au/near target` | where the bit stands on a slanted arrow | 35% and 60% of the way |
| `qpp/au/weight` | a weight other than 1, beside the arrow | small, in the `weight` color, 30% of the way |
| `qpp/au/weight near source`, `qpp/au/weight near target` | where the weight stands on a slanted arrow | 55% and 40% of the way |
| `qpp/au/upper`, `qpp/au/lower` | the two arrows between one pair of states | bent 18° |
| `qpp/au/name` | the name of an automaton state | small, typewriter |

Set the MPS palette with `qpp/mps colors` after loading `qpp-tikz`. Each
value accepts an xcolor name or mix. The preamble sets document-wide colors.
A TeX group around the setting and the fragment limits it to one figure.

```latex
\tikzset{
  qpp/mps colors={site=red!20, left isometry=red!40,
                  right isometry=blue!35, center=violet!50, cut=orange},
  qpp/tn/site 2/.style={fill=blue!20}
}
```

In a `Sites` row the numbered style overrides the ordinary site style at
that position, counting from zero. The example makes the third site blue.

| Palette key | Marks it colors |
|---|---|
| `site` | Ordinary sites and scalar boxes |
| `canonical` | Filled halves of both isometries and the center. Set `left isometry`, `right isometry` or `center` to override one. |
| `background` | Open halves of isometries, automaton states, the gap in the accepting ring, and the ground behind arrow labels. Set `state` to override the state fill. |
| `outline`, `text` | Node outlines and ordinary label text, respectively |
| `bond` | Bonds, physical legs and automaton arrows. Set `transition` to override the arrows. |
| `dimension`, `index`, `cut` | Bond dimensions, physical bit labels and dotted cuts, respectively |

**Size.** A chain of `n` sites is about `n` units wide. Change the units for
one diagram inside a group:

```latex
{\tikzset{qpp/tn/picture/.append style={x=14mm}}\input{stored.tex}}
```

A narrow grid suits tensor diagrams. The arrows of an automaton need room
for their labels: with numbers such as `1/√2` on them, about 18 mm. To
shrink everything alike, put the fragment in a `\scalebox`.

**Notes on a diagram.** The nodes have fixed names, counted from 0: `r<i>t<j>`
is site `j` of row `i`, and `r<i>b<k>s<s>` is automaton state `s` of bond `k`
in row `i`. With `remember picture` a later picture can point at them (LaTeX
then needs two runs):

```latex
{\tikzset{qpp/tn/picture/.append style={remember picture}}\input{stored.tex}}
\begin{tikzpicture}[remember picture, overlay]
  \draw[<-] (r0t3.north east) -- ++(6mm,5mm) node[right] {orthogonality center};
\end{tikzpicture}
```

Every fragment uses the same names, so put such a picture directly after
its fragment.

**The fragment.** It is one `tikzpicture` environment with no empty line
inside, and it ends with `%`, so `\input` adds no space after it.

## Numbers on the arrows

`texNumber` prints a number in closed form when it is one, to nine digits:

| Kind | Example | Printed |
|---|---|---|
| integer | `3` | `3` |
| fraction, denominator up to 64 | `-0.75` | `-\tfrac{3}{4}` |
| square root of such a fraction | `1 / sqrt 2`, `sqrt 3 / 2`, `sqrt (2/3)` | `\tfrac{1}{\sqrt{2}}`, `\tfrac{\sqrt{3}}{2}`, `\sqrt{\tfrac{2}{3}}` |
| one of these times `i` | `0 :+ (-1 / sqrt 2)` | `-\tfrac{1}{\sqrt{2}}i` |
| one of these times a phase `e^{iπp/q}`, `q` up to 64 | `mkPolar (1 / sqrt 2) (5*pi/8)` | `\tfrac{1}{\sqrt{2}}e^{5i\pi/8}` |
| any other number | `0.3 :+ 0.4001`, `1.5e-5` | `0.300+0.400i`, `1.50\cdot 10^{-5}` |

An entry of magnitude up to `1e-9` has no arrow, and an entry within `1e-9`
of 1 has no number on its arrow. Rounding of the size of the machine
precision therefore adds no arrow and changes no number. It can still raise
a bond dimension that a state stores, and a tensor diagram shows the
dimension as stored.

## What the printer checks, and what it does not draw

- **The sites must fit.** The two matrices of a site have one shape, and as
  many columns as the matrices of the next site have rows. Otherwise the
  printer stops with an `error` that names the site, such as
  `Sites: site 0 has 2 columns and site 1 has 1 rows`.
- **The canonical form is read, not tested.** `Stored` marks the isometries
  by the position of `center_site`. It does not multiply any matrices. The
  operations of `QPP.Semantics.MPS.State` keep the center invariant (`MPSTest`
  checks it); a value built by hand, or by
  `QPP.Semantics.MPS.Diagonal.fromDiagMPS`, may carry a `center_site` that the
  drawing shows without its being true.
- **Printing changes nothing.** The sites are neither moved, contracted nor
  compressed.
- **One open chain.** A site has one physical leg, for one bit. The module
  draws no operators with two legs to a site, no conjugated tensors, no
  contraction of two chains and no network of another shape.
- **Automata of small bond dimension.** An automaton row has up to
  `2·D_j·D_{j+1}` arrows at site `j`, and its height grows with the largest
  bond dimension. It reads well up to a bond dimension of about 4. A tensor
  diagram is the same size at any bond dimension.

## Examples, gallery and tests

`cabal run TikZOperators` writes four examples to `output/tikz/`:

| File | Drawing |
|---|---|
| `mps-ghz-unrolled.tex` | the sketch at the top: four GHZ sites as an automaton over their tensor diagram, with a cut at bond 2 |
| `mps-w-automaton.tex` | four sites of a W state, as an automaton that counts the ones |
| `mps-ghz-stored.tex` | the stored GHZ state on four qubits |
| `mps-qft-stored.tex` | `qft 4` of a basis state: a product state with its legs in reversed order |

`make -C latex` compiles them into the gallery
`output/pdf/operator-diagrams.pdf`, on the page "Matrix product states"
(requires `latexmk` and a TeX installation with Forest and quantikz). Their
source is `exercises/TikZOperators.hs`.

`cabal test MPSDiagramTest` runs the tests in `test/MPSDiagramTest.hs`:
pinned drawings of each kind of row, of stacked rows and cuts and of
`texNumber`; the form of the fragment, with no style set in it; and
properties over random operators applied to basis states. A stored state has
a node for each site and one center, its drawn bonds are its
`bondDimensions` above 1, and each logical qubit is on one leg. An automaton
has a state for each bond index and an arrow for each nonzero entry.

## Conventions and source

The tensor diagrams follow the conventions of Rakhshan and Rabusseau,
*Tensor Cookbook: Mastering Tensors through Diagrams* (arXiv:2605.16610),
restricted to what a chain needs and in a fixed layout: a node for a tensor,
a line for an index with its dimension beside it, no line for dimension 1,
and a half-filled node for an isometry. The unrolled automaton is this
module's own drawing of the same matrices.

The module calculates coordinates on the grid and nothing else; all
appearance is in the style file. The description of each function is in the
source, `src/QPP/PrettyPrint/MPS.hs`, and the README at the root of the
repository has a short section on these diagrams beside the other printers.
