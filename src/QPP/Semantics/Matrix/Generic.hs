-- | Matrices of any numbers, and the operations on matrices that the
--   state-vector semantics needs.
--
--   For floating-point numbers, "QPP.Semantics.Matrix" uses the matrices of
--   hmatrix instead, which are faster. For exact numbers,
--   "QPP.Semantics.Matrix.Exact" has a matrix of this kind over one denominator.
module QPP.Semantics.Matrix.Generic
  ( IsMatrix(..), Rows(..), Matrix(..), unit, column, mapEntries, entrywise, dot ) where

import Data.List (intercalate)
import qualified Data.List as L
import Data.Vector (Vector, (!))
import qualified Data.Vector as V
import QPP.Algebra
import QPP.Bit (Bit)
import QPP.Semantics
import QPP.Util (fromBits, ilog2)

-- | Applying an operator to the columns of a matrix takes these operations on
--   its rows.
class Rows m where
  rows      :: m -> Int
  inRows    :: Int -> m -> m       -- the same entries, row by row, in d rows
  transpose :: m -> m
  halves    :: m -> (m, m)         -- the upper and the lower half
  above     :: m -> m -> m
  select    :: [Int] -> m -> m     -- the rows with these numbers

-- | A matrix is an operator, and its columns are state vectors.
class (Semantics m, Rows m) => IsMatrix m where
  basis :: [Bit] -> m              -- the column |bits⟩

-- | A matrix with m rows and n columns, stored row by row.
data Matrix c = Matrix { height, width :: !Int, entries :: !(Vector c) } deriving Eq

-- | The m×n matrix with the entry f i j in row i and column j.
build :: Int -> Int -> (Int -> Int -> c) -> Matrix c
build m n f = Matrix m n (V.generate (m * n) (uncurry f . (`divMod` n)))

at :: Matrix c -> Int -> Int -> c
at (Matrix _ n v) i j = v ! (i * n + j)

-- | The identity on n qubits, and the column |bits⟩.
unit :: Num c => Int -> Matrix c
unit n = build (2^n) (2^n) (\i j -> if i == j then 1 else 0)

column :: Num c => [Bit] -> Matrix c
column bits = build (2 ^ length bits) 1 (\i _ -> if i == fromBits bits then 1 else 0)

mapEntries :: (a -> b) -> Matrix a -> Matrix b
mapEntries f (Matrix m n v) = Matrix m n (V.map f v)

entrywise :: (a -> b -> c) -> Matrix a -> Matrix b -> Matrix c
entrywise f (Matrix m n u) (Matrix p q v)
  | (m, n) == (p, q) = Matrix m n (V.zipWith f u v)
  | otherwise        = error "The matrices have different sizes"

-- | The sum of the products ā·b of the entries.
dot :: (Num c, HasAdjoint c) => Matrix c -> Matrix c -> c
dot a b = V.sum (entries (entrywise (\x y -> adj x * y) a b))

-- The products need only a ring: the entries can be numbers without division,
-- as the numerators of the exact matrices are.

instance (Num c, Eq c) => Semigroup (Matrix c) where
  a <> b
    | width a == height b = build (height a) (width b) $ \i j ->
        sum [ x * y | k <- [0 .. width a - 1], let x = at a i k, x /= 0, let y = at b k j, y /= 0 ]
    | otherwise = error "Matrix product: the sizes do not match"

instance Num c => HasTensorProduct (Matrix c) where
  a ⊗ b = build (height a * height b) (width a * width b) $ \i j ->
    let { (i1, i2) = i `divMod` height b; (j1, j2) = j `divMod` width b } in at a i1 j1 * at b i2 j2

instance Num c => HasDirectSum (Matrix c) where
  a ⊕ b = build (height a + height b) (width a + width b) entry
    where entry i j | i < height a  && j < width a  = at a i j
                    | i >= height a && j >= width a = at b (i - height a) (j - width a)
                    | otherwise                     = 0

instance HasAdjoint c => HasAdjoint (Matrix c) where
  adj a = build (width a) (height a) (\i j -> adj (at a j i))

instance HasQubits (Matrix c) where n_qubits = ilog2 . height

instance Rows (Matrix c) where
  rows                     = height
  inRows d (Matrix m n v)  = Matrix d (m * n `div` d) v
  transpose a              = build (width a) (height a) (\i j -> at a j i)
  halves (Matrix m n v)    = (Matrix h n top, Matrix h n bottom)
    where { h = m `div` 2; (top, bottom) = V.splitAt (h * n) v }
  above a b                = Matrix (height a + height b) (width a) (entries a <> entries b)
  select is (Matrix _ n v) = Matrix (length is) n (V.concat [ V.slice (i * n) n v | i <- is ])

-- Over a field of complex numbers, these matrices are a backend.

instance ComplexNumber c => Operator (Matrix c)

instance ComplexNumber c => HilbertSpace (Matrix c) where
  type Scalar (Matrix c) = c
  c .* a = mapEntries (c *) a
  (.+)   = entrywise (+)
  (.-)   = entrywise (-)
  inner  = dot

instance ComplexNumber c => Semantics (Matrix c) where
  identity       = unit
  gate           = Matrix 2 2 . V.fromList
  permutation ks = select (sourceRows ks) (identity (length ks))

instance ComplexNumber c => IsMatrix (Matrix c) where
  basis = column

-- | One line for each row, with the columns aligned.
instance Show c => Show (Matrix c) where
  show a = intercalate "\n" (map (intercalate "  ") (L.transpose (map pad columns)))
    where columns = [ [ show (at a i j) | i <- [0 .. height a - 1] ] | j <- [0 .. width a - 1] ]
          pad ss  = let w = maximum (map length ss) in [ s ++ replicate (w - length s) ' ' | s <- ss ]
