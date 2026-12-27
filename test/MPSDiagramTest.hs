-- | The TikZ diagrams of matrix product states ("QPP.PrettyPrint.MPS").
--
--   Pinned drawings of small site lists and stored states, the mathLabels of
--   numbers, and properties over random operators: a drawing of a stored
--   state has a node per site, the stored bond dimensions, one center and
--   every logical qubit on one leg; an unrolled automaton has a state per
--   bond index and an arrow per nonzero entry.
module Main where

import Control.Exception (ErrorCall (..), evaluate, try)
import Data.Complex (mkPolar)
import Data.List (isInfixOf, isPrefixOf, sort)
import qualified Data.Vector as V
import qualified Numeric.LinearAlgebra as H

import QPP
import QPP.Numbers.Floating
import qualified QPP.PrettyPrint.MPS as D
import qualified QPP.Semantics.MPS as MPS

import Test.Tasty
import Test.Tasty.HUnit
import Test.Tasty.QuickCheck

import Generators

main :: IO ()
main = defaultMain $ testGroup "MPS diagrams"
  [ tensorDiagrams, storedStates, automata, stacks, numbers, fragments, properties ]

------------------------------------------------------------------------
-- Sites to draw
------------------------------------------------------------------------

site :: Int -> Int -> [ComplexT] -> [ComplexT] -> MPS.Site
site r c m0 m1 = MPS.Site ((r H.>< c) m0) ((r H.>< c) m1)

chain :: Int -> MPS.Site -> MPS.Site -> MPS.Site -> [MPS.Site]
chain n first middle final = [first] ++ replicate (n-2) middle ++ [final]

-- | Amplitude 1/√2 on the bit strings whose bits are all equal.
ghzSites :: Int -> [MPS.Site]
ghzSites n = chain n (site 2 1 [h,0] [0,h]) (site 2 2 [1,0,0,0] [0,0,0,1]) (site 1 2 [1,0] [0,1])
  where h = 1 / sqrt 2

-- | Amplitude 1 on the bit strings of even parity: a 1 swaps the two states.
paritySites :: Int -> [MPS.Site]
paritySites n = chain n (site 2 1 [1,0] [0,1]) (site 2 2 [1,0,0,1] [0,1,1,0]) (site 1 2 [1,0] [0,1])

-- | A product state: every matrix is 1 × 1.
productSites :: [MPS.Site]
productSites = [site 1 1 [1] [0], site 1 1 [h] [h * (0 :+ 1)], site 1 1 [0] [1]]
  where h = 1 / sqrt 2

run :: QOp -> [Bit] -> MPS.MPS
run u bits = MPS.apply (MPS.evalOp u) (MPS.ket bits)

ghz :: Int -> QOp
ghz n = foldr1 (∘) ([Id k ⊗ C X ⊗ Id (n-2-k) | k <- [n-2, n-3 .. 0]] ++ [H ⊗ Id (n-1)])

------------------------------------------------------------------------
-- Reading a drawing
------------------------------------------------------------------------

-- | The statements of a drawing, without the environment and indentation.
statements :: String -> [String]
statements = map (dropWhile (== ' ')) . init . drop 1 . lines

withStyle :: String -> String -> [String]
withStyle style = filter (("[" ++ style) `isPrefixOf`) . map (drop 5) . filter (\l -> "\\node" `isPrefixOf` l || "\\draw" `isPrefixOf` l) . statements

-- | The braced math mathLabels of the statements that use a style, in order.
mathLabels :: String -> String -> [String]
mathLabels style tex = [ between l | l <- statements tex, style `isInfixOf` l ]
  where between l = takeWhile (/= '$') (drop 1 (dropWhile (/= '$') l))

contains :: String -> String -> Assertion
contains tex part = assertBool ("missing " ++ show part ++ " in\n" ++ tex) (part `isInfixOf` tex)

lacks :: String -> String -> Assertion
lacks tex part = assertBool ("unexpected " ++ show part ++ " in\n" ++ tex) (not (part `isInfixOf` tex))

failsWith :: String -> String -> Assertion
failsWith part tex = do
  r <- try (evaluate (length tex))
  case r of
    Left (ErrorCall msg) -> assertBool ("error message " ++ show msg) (part `isInfixOf` msg)
    Right _              -> assertFailure "expected an error"

------------------------------------------------------------------------
-- Tensor diagrams of site lists
------------------------------------------------------------------------

tensorDiagrams :: TestTree
tensorDiagrams = testGroup "Sites"
  [ testCase "Three GHZ sites: nodes, bonds with dimensions, legs with bits" $
      statements (MPS.showTikZSites (ghzSites 3)) @?=
        [ "\\node[qpp/tn/site, qpp/tn/site 0/.try] (r0t0) at (0,0) {$A_{0}$};"
        , "\\node[qpp/tn/site, qpp/tn/site 1/.try] (r0t1) at (1,0) {$A_{1}$};"
        , "\\node[qpp/tn/site, qpp/tn/site 2/.try] (r0t2) at (2,0) {$A_{2}$};"
        , "\\draw[qpp/tn/bond] (r0t0) -- node[qpp/tn/dimension, above] {$2$} (r0t1);"
        , "\\draw[qpp/tn/bond] (r0t1) -- node[qpp/tn/dimension, above] {$2$} (r0t2);"
        , "\\draw[qpp/tn/leg] (r0t0) -- (0,-0.9) node[qpp/tn/index, below] {$b_{0}$};"
        , "\\draw[qpp/tn/leg] (r0t1) -- (1,-0.9) node[qpp/tn/index, below] {$b_{1}$};"
        , "\\draw[qpp/tn/leg] (r0t2) -- (2,-0.9) node[qpp/tn/index, below] {$b_{2}$};"
        ]
  , testCase "A bond of dimension 1 is not drawn" $ do
      let tex = MPS.showTikZSites productSites
      length (withStyle "qpp/tn/site" tex) @?= 3
      lacks tex "qpp/tn/bond"
  , testCase "The tensors take the given name" $
      mathLabels "qpp/tn/site" (MPS.showTikZRows [] [MPS.Sites "B" (ghzSites 2)]) @?= ["B_{0}", "B_{1}"]
  , testCase "A site from the middle of a chain keeps its two open bonds" $
      withStyle "qpp/tn/bond" (MPS.showTikZSites [site 2 2 [1,0,0,0] [0,0,0,1]]) @?=
        [ "[qpp/tn/bond] (-0.5,0) -- node[qpp/tn/dimension, above] {$2$} (r0t0);"
        , "[qpp/tn/bond] (r0t0) -- node[qpp/tn/dimension, above] {$2$} (0.5,0);"
        ]
  , testCase "Bond dimensions may differ along the chain" $
      mathLabels "qpp/tn/dimension" (MPS.showTikZSites [site 2 1 [1,0] [0,1], site 3 2 [1,0,0,1,0,0] [0,0,0,0,1,0], site 1 3 [1,1,1] [0,1,0]])
        @?= ["2", "3"]
  , testCase "No sites, no statements" $
      statements (MPS.showTikZSites []) @?= []
  , testCase "Sites that do not fit are an error that names the site" $ do
      failsWith "site 0 has 2 rows and site 1 has 1 columns"
        (MPS.showTikZSites [site 2 1 [1,0] [0,1], site 1 1 [1] [0]])
      failsWith "the two matrices of site 1 differ in shape"
        (MPS.showTikZSites [site 2 1 [1,0] [0,1], MPS.Site ((1 H.>< 2) [1,0]) ((2 H.>< 2) [1,0,0,1])])
  ]

------------------------------------------------------------------------
-- Stored states
------------------------------------------------------------------------

storedStates :: TestTree
storedStates = testGroup "Stored"
  [ testCase "A basis state: the center, then right isometries, no bonds" $ do
      let tex = MPS.showTikZMPS (MPS.ket [0,1,1])
      map (takeWhile (/= ']')) (withStyle "qpp/tn/" tex) @?=
        [ "[qpp/tn/center", "[qpp/tn/right isometry", "[qpp/tn/right isometry"
        , "[qpp/tn/leg", "[qpp/tn/leg", "[qpp/tn/leg" ]
      lacks tex "qpp/tn/bond"
  , testCase "A GHZ state: left isometries up to the center, bonds of dimension 2" $ do
      let st  = run (ghz 4) [0,0,0,0]
          tex = MPS.showTikZMPS st
      MPS.center_site st @?= 3
      length (withStyle "qpp/tn/left isometry" tex) @?= 3
      length (withStyle "qpp/tn/center" tex) @?= 1
      mathLabels "qpp/tn/dimension" tex @?= ["2", "2", "2"]
      mathLabels "qpp/tn/index" tex @?= ["b_{0}", "b_{1}", "b_{2}", "b_{3}"]
  , testCase "The nodes of a stored state carry no label" $
      contains (MPS.showTikZMPS (MPS.ket [0])) "\\node[qpp/tn/center] (r0t0) at (0,0) {};"
  , testCase "A leg names the logical qubit that its site holds" $ do
      let st = run (Permute [2,0,1]) [0,1,1]
      V.toList (MPS.phys2log st) @?= [1,2,0]
      mathLabels "qpp/tn/index" (MPS.showTikZMPS st) @?= ["b_{1}", "b_{2}", "b_{0}"]
  , testCase "A scalar other than 1 is a node without legs" $ do
      let tex = MPS.showTikZMPS ((MPS.ket [0,1]) { MPS.scalar = 0.5 })
      contains tex "\\node[qpp/tn/scalar] at (-1,0) {$\\tfrac{1}{2}$};"
      lacks (MPS.showTikZMPS (MPS.ket [0,1])) "qpp/tn/scalar"
  , testCase "A state of no qubits is its scalar" $
      statements (MPS.showTikZMPS (MPS.ket [])) @?= ["\\node[qpp/tn/scalar] at (-1,0) {$1$};"]
  ]

------------------------------------------------------------------------
-- Unrolled automata
------------------------------------------------------------------------

automata :: TestTree
automata = testGroup "Automaton"
  [ testCase "Three GHZ sites, with names" $
      statements (MPS.showTikZRows [] [MPS.Automaton [["Fresh"], ["All 0", "All 1"]] (ghzSites 3)]) @?=
        [ "\\node[qpp/au/state] (r0b0s0) at (-0.5,0) {};"
        , "\\node[qpp/au/state] (r0b1s0) at (0.5,0.5) {};"
        , "\\node[qpp/au/state] (r0b1s1) at (0.5,-0.5) {};"
        , "\\node[qpp/au/state] (r0b2s0) at (1.5,0.5) {};"
        , "\\node[qpp/au/state] (r0b2s1) at (1.5,-0.5) {};"
        , "\\node[qpp/au/state, qpp/au/accepting] (r0b3s0) at (2.5,0) {};"
        , "\\draw[qpp/au/start] (-0.9,0) -- (r0b0s0);"
        , "\\node[qpp/au/name, above] at (r0b0s0.north) {Fresh};"
        , "\\node[qpp/au/name, above] at (r0b1s0.north) {All 0};"
        , "\\node[qpp/au/name, below] at (r0b1s1.south) {All 1};"
        , "\\node[qpp/tn/index] at (0,1.25) {$b_{0}$};"
        , "\\node[qpp/tn/index] at (1,1.25) {$b_{1}$};"
        , "\\node[qpp/tn/index] at (2,1.25) {$b_{2}$};"
        , "\\draw[qpp/au/step] (r0b0s0) to node[qpp/au/bit, qpp/au/near target] {$0$} node[qpp/au/weight, above, qpp/au/weight near target] {$\\tfrac{1}{\\sqrt{2}}$} (r0b1s0);"
        , "\\draw[qpp/au/step] (r0b0s0) to node[qpp/au/bit, qpp/au/near target] {$1$} node[qpp/au/weight, below, qpp/au/weight near target] {$\\tfrac{1}{\\sqrt{2}}$} (r0b1s1);"
        , "\\draw[qpp/au/step] (r0b1s0) to node[qpp/au/bit] {$0$} (r0b2s0);"
        , "\\draw[qpp/au/step] (r0b1s1) to node[qpp/au/bit] {$1$} (r0b2s1);"
        , "\\draw[qpp/au/step] (r0b2s0) to node[qpp/au/bit, qpp/au/near source] {$0$} (r0b3s0);"
        , "\\draw[qpp/au/step] (r0b2s1) to node[qpp/au/bit, qpp/au/near source] {$1$} (r0b3s0);"
        ]
  , testCase "Arrows that cross between columns of one size are labelled near their sources" $ do
      let tex = MPS.showTikZAutomaton (paritySites 3)
      contains tex "(r0b1s0) to node[qpp/au/bit, qpp/au/near source] {$1$} (r0b2s1);"
      contains tex "(r0b1s1) to node[qpp/au/bit, qpp/au/near source] {$1$} (r0b2s0);"
      contains tex "(r0b1s0) to node[qpp/au/bit] {$0$} (r0b2s0);"
  , testCase "Two bits between the same pair of states bend apart" $ do
      let tex = MPS.showTikZAutomaton [site 1 1 [1] [0 :+ 1]]
      contains tex "(r0b0s0) to[qpp/au/upper] node[qpp/au/bit] {$0$} (r0b1s0);"
      contains tex "(r0b0s0) to[qpp/au/lower] node[qpp/au/bit] {$1$} node[qpp/au/weight, below] {$i$} (r0b1s0);"
  , testCase "A weight other than 1 is a label of its own, on the outer side of its arrow" $ do
      let tex = MPS.showTikZAutomaton [site 2 2 [0,3,2,0] [5,0,0,7]]
      -- Level arrows: above in the upper half of the row, below in the lower.
      contains tex "(r0b0s0) to node[qpp/au/bit] {$1$} node[qpp/au/weight, above] {$5$} (r0b1s0);"
      contains tex "(r0b0s1) to node[qpp/au/bit] {$1$} node[qpp/au/weight, below] {$7$} (r0b1s1);"
      -- Crossing arrows: each weight on the side away from the other arrow.
      contains tex "(r0b0s0) to node[qpp/au/bit, qpp/au/near source] {$0$} node[qpp/au/weight, below, qpp/au/weight near source] {$2$} (r0b1s1);"
      contains tex "(r0b0s1) to node[qpp/au/bit, qpp/au/near source] {$0$} node[qpp/au/weight, above, qpp/au/weight near source] {$3$} (r0b1s0);"
  , testCase "The label on an arrow is its bit, whatever the weight" $ do
      mathLabels "qpp/au/bit" (MPS.showTikZAutomaton (ghzSites 3)) @?= ["0", "1", "0", "1", "0", "1"]
      length (withStyle "qpp/au/step" (MPS.showTikZAutomaton (ghzSites 3))) @?= 6
      lacks (MPS.showTikZAutomaton (paritySites 3)) "qpp/au/weight"
  , testCase "A zero entry has no arrow" $
      length (withStyle "qpp/au/step" (MPS.showTikZAutomaton productSites)) @?= 4
  , testCase "Without names no name is drawn, and an empty name is skipped" $ do
      lacks (MPS.showTikZAutomaton (ghzSites 3)) "qpp/au/name"
      length (withStyle "qpp/au/name" (MPS.showTikZRows [] [MPS.Automaton [[], ["", "All 1"]] (ghzSites 3)])) @?= 1
  , testCase "Only a single state at an end is a start or accepting state" $ do
      let tex = MPS.showTikZAutomaton [site 2 2 [1,0,0,0] [0,0,0,1]]
      lacks tex "qpp/au/start"
      lacks tex "qpp/au/accepting"
  , testCase "The stored sites of a state can be unrolled too" $ do
      let st  = run (ghz 3) [0,0,0]
          tex = MPS.showTikZAutomaton (V.toList (MPS.sites st))
      length (withStyle "qpp/au/state" tex) @?= 1 + 2 + 2 + 1
  ]

------------------------------------------------------------------------
-- Stacked rows and cuts
------------------------------------------------------------------------

stacks :: TestTree
stacks = testGroup "Rows"
  [ testCase "Later rows are shifted down on the same grid" $ do
      let tex = MPS.showTikZRows [] [MPS.Automaton [] (ghzSites 3), MPS.Sites "A" (ghzSites 3), MPS.Stored (run (ghz 3) [0,0,0])]
      filter ("\\begin{scope}" `isPrefixOf`) (statements tex) @?=
        ["\\begin{scope}[shift={(0,-2.3)}]", "\\begin{scope}[shift={(0,-4.9)}]"]
      contains tex "\\node[qpp/tn/site, qpp/tn/site 2/.try] (r1t2) at (2,0) {$A_{2}$};"
      contains tex "\\node[qpp/tn/center] (r2t2) at (2,0) {};"
  , testCase "A cut runs through all rows at its bond" $ do
      let tex = MPS.showTikZRows [1, 2] [MPS.Automaton [] (ghzSites 3), MPS.Sites "A" (ghzSites 3)]
      take 2 (statements tex) @?=
        [ "\\draw[qpp/tn/cut] (0.5,1.5) -- (0.5,-3.7);"
        , "\\draw[qpp/tn/cut] (1.5,1.5) -- (1.5,-3.7);" ]
  , testCase "Beside a cut the dimension leaves the middle of its bond" $ do
      let tex = MPS.showTikZRows [2] [MPS.Sites "A" (ghzSites 3)]
      contains tex "(r0t0) -- node[qpp/tn/dimension, above] {$2$} (r0t1);"
      contains tex "(r0t1) -- node[qpp/tn/dimension, above, pos=.25] {$2$} (r0t2);"
  , testCase "No rows, no cut" $
      statements (MPS.showTikZRows [1] []) @?= []
  ]

------------------------------------------------------------------------
-- Numbers
------------------------------------------------------------------------

numbers :: TestTree
numbers = testGroup "texNumber"
  [ testCase "Integers and fractions" $
      map D.texNumber [0, 1, -1, 3, 0.5, -0.75, 1/3] @?=
        ["0", "1", "-1", "3", "\\tfrac{1}{2}", "-\\tfrac{3}{4}", "\\tfrac{1}{3}"]
  , testCase "Square roots" $
      map D.texNumber [1 / sqrt 2, -1 / sqrt 3, sqrt 2, sqrt 3 / 2, 2 / sqrt 5, sqrt (2/3)] @?=
        [ "\\tfrac{1}{\\sqrt{2}}", "-\\tfrac{1}{\\sqrt{3}}", "\\sqrt{2}", "\\tfrac{\\sqrt{3}}{2}"
        , "\\tfrac{2}{\\sqrt{5}}", "\\sqrt{\\tfrac{2}{3}}" ]
  , testCase "Imaginary numbers" $
      map D.texNumber [0 :+ 1, 0 :+ (-1), 0 :+ 0.5, 0 :+ (-1 / sqrt 2)] @?=
        ["i", "-i", "\\tfrac{1}{2}i", "-\\tfrac{1}{\\sqrt{2}}i"]
  , testCase "A phase that is a fraction of pi" $
      map D.texNumber [mkPolar 1 (pi/4), mkPolar 1 (-3*pi/4), mkPolar (1 / sqrt 2) (5*pi/8), mkPolar 0.5 (pi/32)] @?=
        [ "e^{i\\pi/4}", "e^{-3i\\pi/4}", "\\tfrac{1}{\\sqrt{2}}e^{5i\\pi/8}", "\\tfrac{1}{2}e^{i\\pi/32}" ]
  , testCase "Other numbers with three decimals" $
      map D.texNumber [0.1234567, -2.71828, 0.3 :+ 0.4001, (-0.3) :+ (-0.4001), 1.5e-5, 123456.7] @?=
        ["0.123", "-2.718", "0.300+0.400i", "-0.300-0.400i", "1.50\\cdot 10^{-5}", "1.23\\cdot 10^{5}"]
  , testCase "Rounding of the size of the machine precision does not show" $
      map D.texNumber [0.7071067811865475, 0.7071067811865476 :+ 1e-17, 1e-13] @?=
        ["\\tfrac{1}{\\sqrt{2}}", "\\tfrac{1}{\\sqrt{2}}", "0"]
  ]

------------------------------------------------------------------------
-- The fragment
------------------------------------------------------------------------

fragments :: TestTree
fragments = testGroup "Fragment"
  [ testCase "One environment, no paragraph break, a protected end of line" $ do
      let tex = MPS.showTikZRows [1] [MPS.Automaton [["Fresh"]] (ghzSites 3), MPS.Sites "A" (ghzSites 3)]
      assertBool "starts the picture" ("\\begin{tikzpicture}[qpp/tn/picture]\n" `isPrefixOf` tex)
      assertBool "ends the picture" ("\\end{tikzpicture}%\n" `isInfixOf` tex)
      lacks tex "\n\n"
  , testCase "Styles stay in LaTeX" $ do
      let tex = MPS.showTikZRows [1] [MPS.Automaton [] (ghzSites 3), MPS.Stored (run (ghz 3) [0,0,0])]
      mapM_ (lacks tex) ["\\tikzset", "fill=", "draw=", "line width", "color"]
  ]

------------------------------------------------------------------------
-- Properties
------------------------------------------------------------------------

-- | A random operator applied to a basis state of its qubits.
randomState :: RandomQOp -> [Bit] -> MPS.MPS
randomState (RandomQOp n u) bits = run u (take n (bits ++ repeat 0))

properties :: TestTree
properties = localOption (QuickCheckTests 50) $ localOption (QuickCheckMaxSize 5) $ testGroup "Properties"
  [ testProperty "A stored state: a node per site, one center, isometries on its two sides" $
      \op bits ->
        let st  = randomState op bits
            n   = n_qubits st
            c   = MPS.center_site st
            tex = MPS.showTikZMPS st
        in counterexample tex $
             length (withStyle "qpp/tn/left isometry" tex) === c
             .&&. length (withStyle "qpp/tn/center" tex) === 1
             .&&. length (withStyle "qpp/tn/right isometry" tex) === n - 1 - c
  , testProperty "A stored state: the bonds drawn are the stored bond dimensions above 1" $
      \op bits ->
        let st = randomState op bits
        in mathLabels "qpp/tn/dimension" (MPS.showTikZMPS st)
             === [ show d | d <- V.toList (MPS.bondDimensions st), d /= 1 ]
  , testProperty "A stored state: every logical qubit is on one leg, in the stored order" $
      \op bits ->
        let st   = randomState op bits
            legs = mathLabels "qpp/tn/index" (MPS.showTikZMPS st)
        in legs === [ "b_{" ++ show q ++ "}" | q <- V.toList (MPS.phys2log st) ]
           .&&. sort legs === sort [ "b_{" ++ show q ++ "}" | q <- [0 .. n_qubits st - 1] ]
  , testProperty "An automaton: a state per bond index and an arrow per nonzero entry" $
      \op bits ->
        let st    = randomState op bits
            ss    = V.toList (MPS.sites st)
            tex   = MPS.showTikZAutomaton ss
            dims  = V.toList (MPS.bondDimensions st) ++ [1]
            entry = sum [ length (filter ((> 1e-9) . magnitude) (concat (H.toLists m)))
                        | MPS.Site m0 m1 <- ss, m <- [m0, m1] ]
        in counterexample tex $
             length (withStyle "qpp/au/state" tex) === sum dims
             .&&. length (withStyle "qpp/au/step" tex) === entry
  , testProperty "Printing is the same for a state and for its list of sites" $
      \op bits ->
        let st = randomState op bits
            ss = V.toList (MPS.sites st)
        in mathLabels "qpp/tn/dimension" (MPS.showTikZSites ss) === mathLabels "qpp/tn/dimension" (MPS.showTikZMPS st)
  ]
