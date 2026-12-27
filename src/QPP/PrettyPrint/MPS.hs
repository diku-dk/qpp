-- | Diagrams of matrix product states, drawn with TikZ.
--
-- Load @latex/qpp-tikz.sty@ in the surrounding LaTeX document. The output is
-- a fragment suitable for @\\input@. It names styles and never sets one, so
-- the document decides how a diagram looks.
--
-- A diagram is a stack of rows on one grid: site @j@ stands at horizontal
-- position @j@, and bond @k@, between sites @k-1@ and @k@, at @k - 1/2@. A row
-- is one of three drawings.
--
-- * 'Sites' and 'Stored' are tensor diagrams. A site is a node, and each of
--   its indices is a line: a bond to the next site with its dimension beside
--   it, and a physical leg downwards with the name of its bit. A bond of
--   dimension 1 is not drawn. In 'Stored', a half-filled node is an isometry.
--   Its filled half faces the orthogonality center, which is filled, and
--   contracting the node with its conjugate over the indices of the open half
--   gives the identity.
--
-- * 'Automaton' reads the same site matrices as a weighted finite automaton
--   and unrolls it over the bit string. Bond @k@ has a column of @D_k@
--   automaton states, one for each index of the bond. For each nonzero entry
--   @(r, c)@ of the matrix of bit @b@ at site @j@ an arrow labelled @b@ leads
--   from state @c@ of bond @j@ to state @r@ of bond @j+1@: the columns of a
--   site matrix are the old states and its rows the new ones. The entry is the
--   weight of the arrow. A weight other than 1 is a second label beside the
--   arrow, in a colour of its own, so that a digit on an arrow is always a
--   bit.
--
-- A cut is a dotted vertical line at a bond, through all rows. It crosses as
-- many automaton states as the bond has dimensions.
--
-- The tensor diagrams follow the conventions of Rakhshan and Rabusseau,
-- /Tensor Cookbook: Mastering Tensors through Diagrams/ (arXiv:2605.16610),
-- in a fixed layout. Printing does not change or contract the sites, and
-- the tensor diagrams do not depend on the entries of the matrices.
--
-- "QPP.Semantics.MPS" re-exports the printers, so a program that imports it
-- as @MPS@ writes @MPS.showTikZMPS state@. The umbrella module "QPP" does
-- not: these diagrams draw the representation of one backend.
module QPP.PrettyPrint.MPS
  ( DiagramRow (..)
  , showTikZRows
  , showTikZSites, showTikZMPS, showTikZAutomaton
  , texNumber
  ) where

import Data.Complex (phase)
import qualified Data.Vector as V
import Numeric (showFFloat)
import Numeric.LinearAlgebra (atIndex, cols, rows)
import QPP.Numbers.Floating (ComplexT, Complex ((:+)), magnitude)
import QPP.Semantics.MPS.State (MPS (..), Site (..))

-- | One row of a diagram.
data DiagramRow
  = Automaton [[String]] [Site]
    -- ^ The site matrices as an automaton, unrolled over the bit string. The
    --   names are LaTeX text: the @k@th list names the automaton states of
    --   bond @k@, from index 0. A missing or empty name leaves a state bare.
  | Sites String [Site]
    -- ^ The sites as a tensor diagram. The string is the math name of the
    --   tensors; site @j@ is labelled with that name and the subscript @j@.
  | Stored MPS
    -- ^ A state as the MPS semantics stores it: its canonical form, and on
    --   each physical leg the bit of the logical qubit that the site holds.
    --   A scalar other than 1 is a node without legs.
  deriving (Show, Eq)

-- | The sites as a tensor diagram, named @A@.
showTikZSites :: [Site] -> String
showTikZSites ss = showTikZRows [] [Sites "A" ss]

-- | A stored state as a tensor diagram with its canonical form.
showTikZMPS :: MPS -> String
showTikZMPS m = showTikZRows [] [Stored m]

-- | The sites as an unrolled automaton without names.
showTikZAutomaton :: [Site] -> String
showTikZAutomaton ss = showTikZRows [] [Automaton [] ss]

-- | Rows from top to bottom on one grid, with a cut at each of the given
--   bonds. The sites of a row must fit: the matrices of a site have one
--   shape, and as many rows as the next site's have columns.
showTikZRows :: [Int] -> [DiagramRow] -> String
showTikZRows cuts rs =
  unlines (["\\begin{tikzpicture}[qpp/tn/picture]"] ++ map ("  " ++) (cutLines ++ concat placed))
    ++ "\\end{tikzpicture}%\n"
  where
    drawn = zipWith (drawRow cuts) [0 :: Int ..] rs
    offsets = rowOffsets drawn
    placed = zipWith place offsets drawn
    place y d
      | y == 0    = body d
      | otherwise = ["\\begin{scope}[shift={(0," ++ number y ++ ")}]"]
                    ++ map ("  " ++) (body d) ++ ["\\end{scope}"]
    cutLines = case zip offsets drawn of
      [] -> []
      placedRows ->
        let high = maximum [y + top d | (y, d) <- placedRows]
            low  = minimum [y + bottom d | (y, d) <- placedRows]
        in [ "\\draw[qpp/tn/cut] " ++ point (bondX k) high ++ " -- " ++ point (bondX k) low ++ ";"
           | k <- cuts ]

-- A row in its own coordinates: its axis is y = 0, and it reaches from
-- 'top' down to 'bottom'.
data Drawn = Drawn { top :: Double, bottom :: Double, body :: [String] }

-- The vertical position of each row's axis. The first axis is at 0.
rowOffsets :: [Drawn] -> [Double]
rowOffsets [] = []
rowOffsets (d : ds) = scanl next 0 (zip (d : ds) ds)
  where next y (above, below) = y + bottom above - rowGap - top below

rowGap :: Double
rowGap = 0.3

drawRow :: [Int] -> Int -> DiagramRow -> Drawn
drawRow cuts i row = case row of
  Automaton names ss -> drawAutomaton prefix names ss
  Sites name ss      -> drawChain cuts prefix siteStyle bit (bondDims "Sites" ss) Nothing
    where siteStyle j = ("qpp/tn/site, qpp/tn/site " ++ show j ++ "/.try",
                         "$" ++ name ++ "_{" ++ show j ++ "}$")
  Stored m           -> drawChain cuts prefix style leg (bondDims "Stored" ss) factor
    where
      ss = V.toList (sites m)
      style j = (case compare j (center_site m) of
                   LT -> "qpp/tn/left isometry"
                   EQ -> "qpp/tn/center"
                   GT -> "qpp/tn/right isometry", "")
      leg j = bit (phys2log m V.! j)
      factor | scalar m == 1 && not (null ss) = Nothing
             | otherwise                      = Just (scalar m)
  where
    prefix = "r" ++ show i
    bit j = "$b_{" ++ show j ++ "}$"

-- The bond dimensions D_0 .. D_n of a list of sites.
bondDims :: String -> [Site] -> [Int]
bondDims _ [] = []
bondDims what ss@(s : _) = cols (a0 s) : zipWith check [0 :: Int ..] ss
  where
    check j (Site m0 m1)
      | (rows m0, cols m0) /= (rows m1, cols m1) =
          error (what ++ ": the two matrices of site " ++ show j ++ " differ in shape")
      | otherwise = case drop (j + 1) ss of
          Site n0 _ : _ | cols n0 /= rows m0 ->
            error (what ++ ": site " ++ show j ++ " has " ++ show (rows m0)
                   ++ " rows and site " ++ show (j + 1) ++ " has " ++ show (cols n0) ++ " columns")
          _ -> rows m0

-- A chain of nodes with bonds and physical legs. The bonds at the two ends
-- are open; they are drawn like the others, when their dimension is not 1.
drawChain :: [Int] -> String -> (Int -> (String, String)) -> (Int -> String) -> [Int]
          -> Maybe ComplexT -> Drawn
drawChain cuts prefix nodeOf legOf dims factor = Drawn 0.9 (-1.4) (scalarNode ++ nodes ++ bonds ++ legs)
  where
    n = length dims - 1
    name j = prefix ++ "t" ++ show j
    scalarNode = [ "\\node[qpp/tn/scalar] at " ++ point (-1) 0 ++ " {$" ++ texNumber c ++ "$};"
                 | Just c <- [factor] ]
    nodes = [ "\\node[" ++ style ++ "] (" ++ name j ++ ") at " ++ point (fromIntegral j) 0
              ++ " {" ++ label ++ "};"
            | j <- [0 .. n - 1], let (style, label) = nodeOf j ]
    bonds = [ "\\draw[qpp/tn/bond] " ++ from ++ " -- node[qpp/tn/dimension, above" ++ aside
              ++ "] {$" ++ show d ++ "$} " ++ to ++ ";"
            | (k, d) <- zip [0 ..] dims, d /= 1
            , let from | k == 0    = point (bondX 0) 0
                       | otherwise = "(" ++ name (k - 1) ++ ")"
                  to   | k == n    = point (bondX n) 0
                       | otherwise = "(" ++ name k ++ ")"
                  -- Beside a cut the dimension moves off the middle of the bond.
                  aside | k `elem` cuts && k > 0 && k < n = ", pos=.25"
                        | otherwise                       = ""
            ]
    legs = [ "\\draw[qpp/tn/leg] (" ++ name j ++ ") -- " ++ point (fromIntegral j) (-0.9)
             ++ " node[qpp/tn/index, below] {" ++ legOf j ++ "};"
           | j <- [0 .. n - 1] ]

-- The unrolled automaton. State i of bond k is the node <prefix>b<k>s<i>,
-- with index 0 at the top of its column.
drawAutomaton :: String -> [[String]] -> [Site] -> Drawn
drawAutomaton prefix names ss = Drawn (half + 1.0) (-half - 0.6) (states ++ start ++ stateNames ++ bits ++ steps)
  where
    dims = bondDims "Automaton" ss
    n = length ss
    half = fromIntegral (maximum (1 : dims) - 1) / 2 :: Double
    node k i = prefix ++ "b" ++ show k ++ "s" ++ show i
    height d i = fromIntegral (d - 1) / 2 - fromIntegral i :: Double
    -- A single state at an end is the start state or the accepting state.
    start = [ "\\draw[qpp/au/start] " ++ point (bondX 0 - 0.4) 0 ++ " -- (" ++ node 0 0 ++ ");"
            | take 1 dims == [1] ]
    states = [ "\\node[" ++ style ++ "] (" ++ node k i ++ ") at " ++ point (bondX k) (height d i) ++ " {};"
             | (k, d) <- zip [0 :: Int ..] dims, i <- [0 .. d - 1]
             , let style | k == n && d == 1 && n > 0 = "qpp/au/state, qpp/au/accepting"
                         | otherwise                 = "qpp/au/state" ]
    -- Names stand above the upper half of a column and below the lower half.
    stateNames = [ "\\node[qpp/au/name, " ++ side ++ "] at (" ++ node k i ++ "." ++ anchor ++ ") {" ++ text ++ "};"
                 | (k, d, column) <- zip3 [0 :: Int ..] dims names
                 , (i, text) <- zip [0 .. d - 1] column, not (null text)
                 , let (side, anchor) | 2 * i < d = ("above", "north")
                                      | otherwise = ("below", "south") ]
    bits = [ "\\node[qpp/tn/index] at " ++ point (fromIntegral j) (half + 0.75) ++ " {$b_{" ++ show j ++ "}$};"
           | j <- [0 .. n - 1] ]
    steps = concat (zipWith3 siteSteps [0 :: Int ..] ss (zip dims (drop 1 dims)))
    -- An arrow leads from the state `old` of bond j to the state `new` of
    -- bond j+1, and its weight is the entry in row `new` and column `old`.
    siteSteps j (Site m0 m1) (dl, dr) =
      [ "\\draw[qpp/au/step] (" ++ node j old ++ ") to" ++ bend ++ " node[qpp/au/bit" ++ slanted ++ "] {$"
        ++ show b ++ "$}" ++ weight ++ " (" ++ node (j + 1) new ++ ");"
      | old <- [0 .. dl - 1], new <- [0 .. dr - 1]
      , (b, m, other) <- [(0 :: Int, m0, m1), (1, m1, m0)]
      , let e = m `atIndex` (new, old), present e
      , let (hl, hr) = (height dl old, height dr new)
            -- Two bits between the same pair of states bend apart.
            bent = present (other `atIndex` (new, old))
            bend | not bent  = ""
                 | b == 0    = "[qpp/au/upper]"
                 | otherwise = "[qpp/au/lower]"
            -- The bit stands on the arrow. On a slanted arrow it stands
            -- where the arrows are apart: near the wider of the two columns.
            -- The weight stands a fifth of the arrow away from the bit, at
            -- the fraction 'at' of the way. The styles set the same places.
            (slanted, weightPlace, at)
              | hl == hr  = ("", "", 0.3)
              | dl < dr   = (", qpp/au/near target", ", qpp/au/weight near target", 0.4)
              | otherwise = (", qpp/au/near source", ", qpp/au/weight near source", 0.55)
            -- A weight other than 1 is a label of its own beside the arrow,
            -- on the outer side: away from the axis of the row, and for a
            -- bent arrow away from the other arrow of its pair.
            side | bent                     = if b == 0 then "above" else "below"
                 | hl + at * (hr - hl) >= 0 = "above"
                 | otherwise                = "below"
            weight | magnitude (e - 1) < tolerance = ""
                   | otherwise = " node[qpp/au/weight, " ++ side ++ weightPlace ++ "] {$"
                                 ++ texNumber e ++ "$}" ]

present :: ComplexT -> Bool
present e = magnitude e > tolerance

tolerance :: Double
tolerance = 1e-9

bondX :: Int -> Double
bondX k = fromIntegral k - 0.5

point :: Double -> Double -> String
point x y = "(" ++ number x ++ "," ++ number y ++ ")"

-- A coordinate with at most two decimals and no trailing zeros.
number :: Double -> String
number v
  | r == fromInteger (round r) = show (round r :: Integer)
  | otherwise = reverse (dropWhile (== '0') (reverse (showFFloat (Just 2) r "")))
  where r = fromInteger (round (v * 100)) / 100 :: Double

-- | A complex number as LaTeX math. A number that is, to nine digits, an
--   integer, a fraction with a denominator up to 64, the square root of one,
--   or such a number times @i@ or times @e^{i\\pi t}@ with such a fraction
--   @t@, is printed in that form. Any other number is printed with three
--   decimals, or with three digits and a power of ten.
texNumber :: ComplexT -> String
texNumber z@(re :+ im)
  | magnitude z < tolerance = "0"
  | abs im < tolerance = sign re ++ positive (abs re)
  | abs re < tolerance = sign im ++ unit (abs im) ++ "i"
  | Just (p, q) <- smallFraction (abs (phase z) / pi) =
      unit (magnitude z) ++ "e^{" ++ sign (phase z) ++ (if p == 1 then "" else show p)
      ++ "i\\pi/" ++ show q ++ "}"
  | otherwise = sign re ++ decimal (abs re) ++ (if im < 0 then "-" else "+") ++ decimal (abs im) ++ "i"
  where
    sign v = if v < 0 then "-" else ""
    unit v = if abs (v - 1) < tolerance then "" else positive v

-- A positive real number.
positive :: Double -> String
positive x = case (smallFraction x, smallFraction (x * x)) of
  (Just (p, 1), _) -> show p
  (Just (p, q), _) -> fraction (show p) (show q)
  (_, Just (p, q)) | p < 1000 -> case (root p, root q) of
    (_, Just 1)       -> "\\sqrt{" ++ show p ++ "}"
    (_, Just s)       -> fraction ("\\sqrt{" ++ show p ++ "}") (show s)
    (Just s, Nothing) -> fraction (show s) ("\\sqrt{" ++ show q ++ "}")
    _                 -> "\\sqrt{" ++ fraction (show p) (show q) ++ "}"
  _ -> decimal x
  where
    fraction a b = "\\tfrac{" ++ a ++ "}{" ++ b ++ "}"
    root :: Integer -> Maybe Integer
    root v = let s = round (sqrt (fromInteger v :: Double)) in if s * s == v then Just s else Nothing

-- The fraction p/q in lowest terms that a positive number equals to nine
-- digits, if one has a denominator up to 64 and, unless the number is an
-- integer, a numerator below 1000.
smallFraction :: Double -> Maybe (Integer, Integer)
smallFraction x = case [ (p, q) | q <- [1 .. 64], let p = round (x * fromInteger q)
                                , p > 0, q == 1 || p < 1000
                                , abs (x - fromInteger p / fromInteger q) < tolerance * max 1 x ] of
  pq : _ -> Just pq
  []     -> Nothing

decimal :: Double -> String
decimal x
  | x >= 0.001 && x < 1000 = showFFloat (Just 3) x ""
  | otherwise = showFFloat (Just 2) (x / 10 ^^ e) "" ++ "\\cdot 10^{" ++ show e ++ "}"
  where e = floor (logBase 10 x) :: Int
