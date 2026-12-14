{-# LANGUAGE BangPatterns #-}

-- | Matrix product states: the data type and its operations.
--
--   A state on n qubits is a chain of n /sites/. Site j holds two matrices,
--   one for each value of its bit, and the amplitude of the bit string
--   b₀…bₙ₋₁ is the matrix product
--
--   >  scalar · Aₙ₋₁^{bₙ₋₁} ⋯ A₁^{b₁} A₀^{b₀}
--
--   The matrix of qubit 0 stands on the right, as the first of a composition
--   of maps does. The matrices of site 0 have one column and those of site
--   n-1 one row. A matrix of site j has one column for each value of bond j,
--   the bond before the site, and one row for each value of bond j+1, the
--   bond after it. The number of columns of the matrices of site j is the
--   /bond dimension/ at bond j.
--
--   Most of the literature writes the product in the order of the sites,
--   A₀^{b₀} ⋯ Aₙ₋₁^{bₙ₋₁}. Its matrices are the transposes of the ones here.
--
--   == The operations of the semantics
--
--   "QPP.Semantics.MPS" evaluates a `QOp` with five operations:
--
--   [`scale`]    multiplies the state by a number.
--   [`gate`]     applies a 2×2 matrix to a qubit. It changes one site and no
--                bond dimension.
--   [`project`]  projects a qubit onto a value.
--   [`permute`]  changes the order of the qubits and no site.
--   [`sumOn`]    adds two states. Of the five, only the sum changes a bond
--                dimension.
--
--   == Canonical form
--
--   A site is /left-canonical/ if A⁰A⁰† + A¹A¹† = I and /right-canonical/ if
--   A⁰†A⁰ + A¹†A¹ = I. Left and right are places in the chain, where qubit 0
--   is on the left. Every state is kept in /canonical form/: the sites
--   before the /centre/ `center_site` are left-canonical, and the sites after
--   it are right-canonical. The singular values of the centre and a
--   neighbour, contracted, are then the Schmidt coefficients of the state at
--   the bond between the two. Compression and truncation rely on this, and
--   so do the probabilities of a measurement, which are read from the centre
--   alone.
--
--   A `step` moves the centre by one site with one singular value
--   decomposition, and `compress` brings the bond dimensions of a range of
--   sites down to the Schmidt ranks. Every operation of this module returns
--   a state in canonical form. `QPP.MPS.Diagonal.fromDiagMPS` is the one
--   exception.
--
--   == Qubits and sites
--
--   The five operations take qubits. `permute` moves no site: `log2phys`
--   records the site of each qubit and `phys2log` the qubit of each site.
--   The functions on the chain (`step`, `moveCenter`, `compress`,
--   `addWithin`, `swapSites`) take positions of sites.
--
--   == Profiles
--
--   A `Profile` counts the decompositions of a run and adds up what its
--   truncations discard. A state carries the profile of the run in progress
--   in its field `profile`, and every `step` adds to it. The two terms of a
--   sum were computed from one state and both carry its profile, which
--   `sumOn` counts once. `profiled` runs a
--   function on a state and returns the profile beside the result. Outside a
--   run the field is empty: `profiled`, and with it `.+`, `⊗`, `measure1`
--   and `apply` of the semantics, return states with an empty profile.
module QPP.MPS where

import Data.Complex (Complex(..), cis, conjugate, magnitude, realPart)
import qualified Data.Vector as V
import Data.Vector ((!), Vector, (//))
import qualified Data.Vector.Generic as G
import Data.Bits (shiftL, testBit, (.|.))
import Data.List (foldl')
import QPP.Syntax
import QPP.Util
import QPP.Semantics hiding (tol)   -- this module's `tol` is the EvalCfg field
import QPP.Semantics.Matrix (CMat, CVec)
import qualified QPP.Semantics.Matrix as MS
import qualified Data.PQueue.Prio.Min as PriorityQ

import Numeric.LinearAlgebra (
  (><), (<#), (#>), (|||), (===), atIndex, tr, rows, cols, size, diagBlock,
  compactSVD, dot, subMatrix
  )
import qualified Numeric.LinearAlgebra as H
import Numeric.IEEE(epsilon)
import GHC.Stack (HasCallStack)


--------------------------------------------------------------------------------
-- Sites and states
--------------------------------------------------------------------------------

-- | A site: the matrix of the bit 0 and the matrix of the bit 1. Both have
--   one column for each value of the bond before the site and one row for
--   each value of the bond after it.
data Site = Site { a0 :: !CMat, a1 :: !CMat } deriving (Show,Eq)

-- | A matrix product state. The module header describes the canonical form,
--   the order of the qubits and the profile.
data MPS = MPS
  { scalar      :: !ComplexT       -- ^ a factor of every amplitude
  , sites       :: !(Vector Site)  -- ^ the chain of sites
  , center_site :: !Int            -- ^ the position of the centre
  , log2phys    :: !(Vector Int)   -- ^ the site of each qubit
  , phys2log    :: !(Vector Int)   -- ^ the qubit of each site
  , cfg         :: !EvalCfg        -- ^ what a decomposition keeps
  , profile     :: !Profile        -- ^ the statistics of the run in progress
  } deriving (Show,Eq)

nSites :: MPS -> Int
nSites = V.length . sites

instance HasQubits MPS where n_qubits = nSites

-- | The position of the site that holds a qubit.
siteOf :: MPS -> Int -> Int
siteOf ψ q = log2phys ψ ! q

-- | The basis state of a bit string, most significant bit first. Every
--   matrix is 1×1, so the state is in canonical form with any centre.
ket :: [Bit] -> MPS
ket bs = MPS { scalar = 1:+0, sites = V.fromList (map site bs), center_site = 0
             , log2phys = order, phys2log = order, cfg = defaultCfg, profile = mempty }
  where
    site b = let v0 = if b==0 then 1:+0 else 0:+0
             in Site ((1><1) [v0]) ((1><1) [1-v0])
    order  = V.generate (length bs) id

-- | The bond dimensions D₀,…,Dₙ₋₁: the number of columns of each site.
bondDimensions :: MPS -> Vector Int
bondDimensions = fmap (cols . a0) . sites

maxBondDimension :: MPS -> Int
maxBondDimension = maximum . V.toList . bondDimensions


--------------------------------------------------------------------------------
-- Configuration and profile
--------------------------------------------------------------------------------

-- | What a decomposition keeps. `Exact` keeps every singular value that is
--   not zero to rounding. `Truncate` keeps at most `maxBond` of them, the
--   largest.
data Trunc = Exact | Truncate { maxBond :: !Int, svd_r :: !Double }
        deriving (Show,Eq)

data EvalCfg    = EvalCfg { trunc :: !Trunc, tol :: !Double } deriving (Show,Eq)

defaultCfg :: EvalCfg
defaultCfg = EvalCfg { trunc = Exact, tol = 1e-12 }

approxCfg :: Int -> Double -> EvalCfg
approxCfg maxbond svd_r = EvalCfg
  { trunc = Truncate { maxBond = maxbond, svd_r = svd_r }
  , tol = 1e-12
  }

-- | The configuration of a state that is combined from two: the less
--   accurate truncation of the two.
truncMax :: EvalCfg -> EvalCfg -> EvalCfg
truncMax c1 c2 = EvalCfg
  { trunc = case (trunc c1, trunc c2) of
      (Exact, t) -> t
      (t, Exact) -> t
      (Truncate m1 e1, Truncate m2 e2) -> Truncate (min m1 m2) (max e1 e2)
  , tol = max (tol c1) (tol c2)
  }

-- | The statistics of a run. `decompose` creates the profile of one
--   decomposition, and `<>` combines the profiles of a run in the order of
--   its decompositions.
data Profile = Profile
  { nSVDs           :: !Int
  , maxBondDim      :: !Int    -- ^ largest bond dimension kept by a decomposition
  , discardedWeight :: !Double -- ^ Σ δᵢ, δᵢ = Σ_{k≥χ} σ_k² per truncation
  , normError       :: !Double -- ^ Σ √δᵢ: 2-norm error bound across unitary
                               --   segments and adds; heuristic across
                               --   measurement renormalization
  } deriving (Show, Eq)

instance Semigroup Profile where
  Profile n b w e <> Profile n' b' w' e' =
    Profile (n + n') (max b b') (w + w') (e + e')

instance Monoid Profile where
  mempty = Profile 0 0 0 0

-- | The state with an empty profile.
fresh :: MPS -> MPS
fresh ψ = ψ { profile = mempty }

-- | The state with an empty profile, and the profile that it carried.
atRest :: MPS -> (MPS, Profile)
atRest ψ = (fresh ψ, profile ψ)

-- | Run a function on a state and return the profile of the run beside the
--   result.
profiled :: (MPS -> MPS) -> MPS -> (MPS, Profile)
profiled f = atRest . f . fresh


--------------------------------------------------------------------------------
-- Operations on one qubit
--------------------------------------------------------------------------------

-- | Multiply the state by a number.
scale :: ComplexT -> MPS -> MPS
scale c ψ = ψ { scalar = c * scalar ψ }

-- | The scalar e^{iπq} of `Phase q`.
cisPi :: Rational -> ComplexT
cisPi q = cis (piRadians q)

-- | A 2×2 matrix U on a qubit. The two matrices of the qubit's site become
--   A'ˢ = Σₜ Uₛₜ Aᵗ, and no other site changes. If U is unitary, a left- or
--   right-canonical site stays so, and the state stays in canonical form.
gate :: CMat -> Int -> MPS -> MPS
gate u q ψ = ψ { sites = sites ψ // [(p, Site (new 0) (new 1))] }
  where
    p          = siteOf ψ q
    Site x0 x1 = sites ψ ! p
    new s      = (u `atIndex` (s,0)) .* x0 + (u `atIndex` (s,1)) .* x1

-- | The projector of a qubit onto the value v, which keeps the matrix of v
--   at the qubit's site and replaces the other by zeros. The projector is
--   not unitary, so the centre is moved to the site first: the centre has no
--   condition to keep. The result is not normalized.
project :: Bit -> Int -> MPS -> MPS
project v q ψ = gate (MS.measureProjection 1 0 v) q (moveCenter (siteOf ψ q) ψ)


--------------------------------------------------------------------------------
-- Canonical form: the step, the centre and compression
--------------------------------------------------------------------------------

(.*.) :: CMat -> CMat -> CMat
(.*.) = (H.<>) -- HMatrix <> conflicts with Prelude.<>

-- | Two neighbouring sites contracted over their bond, with the matrices A
--   of the first site and B of the second:
--
--   >      [ B⁰ ]             [ B⁰A⁰  B⁰A¹ ]
--   >  Θ = [ B¹ ] [ A⁰ A¹ ] = [ B¹A⁰  B¹A¹ ]
--
--   The rows of Θ belong to the bit of the second site and to the bond after
--   it, and the columns to the bit of the first site and to the bond before
--   it. The two sites enter every amplitude through one of the four blocks,
--   so two other sites with the same Θ represent the same state.
theta :: Site -> Site -> CMat
theta a b = (a0 b === a1 b) .*. (a0 a ||| a1 a)

-- | s descending. Return first i with s!i < cutoff, or n if none.
--   Locates the truncation rank in a singular-value spectrum.
firstBelow :: (G.Vector v a, Ord a) => a -> v a -> Int
firstBelow cutoff s = go 0 (G.length s)
  where
    go !lo !hi
      | lo >= hi           = lo
      | s G.! mid < cutoff = go lo mid
      | otherwise          = go (mid+1) hi
      where
        !mid = (lo+hi) `div` 2

-- | The singular value decomposition Θ = U Σ V† with the χ largest singular
--   values that the configuration keeps, and the profile of this one
--   decomposition. It is the only place where a profile is created.
--
--   `Exact` keeps the singular values that are at least `tol` times the
--   largest. `compactSVD` alone drops only what is below the machine
--   precision, and the rounding of earlier steps leaves singular values well
--   above that, which a long run would store as bond dimension. They are no
--   part of the state, so they are not counted as discarded weight. The
--   comparison is with the weights of the state only where the singular
--   values are Schmidt coefficients, with the centre in the pair of sites. A
--   caller that decomposes other sites sets `tol = 0`, as `compress` does
--   for its first sweep.
--
--   `Truncate` keeps at most `maxBond` singular values, and of these the
--   ones above the relative threshold that hmatrix's @compactSVDTol@ would
--   use, scaled by `svd_r`. The squared singular values that it leaves out
--   are the discarded weight δ. All three factors are cut alike, since the
--   callers multiply them with one another.
decompose :: EvalCfg -> CMat -> ((CMat, H.Vector Double, CMat), Profile)
decompose c m =
  ((H.takeColumns chi u, H.subVector 0 chi s, H.takeColumns chi v), Profile 1 chi δ (sqrt δ))
  where
    (u,s,v) = compactSVD m
    (chi,δ) = case trunc c of
      Exact -> (max 1 (firstBelow (tol c * H.norm_Inf s) s), 0)
      Truncate{maxBond,svd_r} ->
        let svd_tol = svd_r*g*epsilon*k where g = H.norm_Inf s
                                              k = fromIntegral (max (rows m) (cols m))
            kept    = min maxBond (firstBelow svd_tol s)
        in (kept, H.sumElements (H.subVector kept (size s - kept) (s*s)))

-- | The profile of a decomposition, as a statement about the state. The
--   singular values are those of the stored sites, and the state is `scalar`
--   times what the sites hold, so the weight that a truncation discards from
--   the state carries |scalar|² and its norm error |scalar|.
stateProfile :: MPS -> Profile -> Profile
stateProfile m p =
  let c = magnitude (scalar m)
  in p { discardedWeight = c*c * discardedWeight p, normError = c * normError p }

-- | One step on the sites j and j+1. With their Θ decomposed as U Σ V†, the
--   left and the right block of the right factor replace site j, and the
--   upper and the lower block of the left factor replace site j+1. The
--   factors are UΣ and V† if the centre goes to site j+1, and U and ΣV† if
--   it goes to site j. The product of the new sites is Θ again, up to what a
--   truncation leaves out, and the bond between them has as many values as
--   singular values were kept.
--
--   If the centre is one of the two sites, the step moves it to site c and
--   keeps the canonical form.
step :: Int -> Int -> MPS -> MPS
step = stepWith id

-- | A `step` that decomposes f Θ in place of Θ. `swapSites` exchanges the
--   two bits of Θ this way.
stepWith :: (CMat -> CMat) -> Int -> Int -> MPS -> MPS
stepWith f j c ψ
  | j < 0 || j+1 >= nSites ψ =
      error ("step: sites " ++ show j ++ " and " ++ show (j+1) ++ " of " ++ show (nSites ψ))
  | otherwise =
      ψ { sites       = sites ψ // [(j, Site left right), (j+1, Site upper lower)]
        , center_site = c
        , profile     = profile ψ <> stateProfile ψ p }
  where
    θ            = f (theta (sites ψ ! j) (sites ψ ! (j+1)))
    ((u,s,v), p) = decompose (cfg ψ) θ
    σ            = H.complex s
    (lhs, rhs)
      | c == j    = (u, H.asColumn σ * tr v)     -- U and ΣV†
      | otherwise = (u * H.asRow σ, tr v)        -- UΣ and V†
    (upper, lower) = (H.takeRows    dl lhs, H.dropRows    dl lhs) where dl = rows θ `div` 2
    (left, right)  = (H.takeColumns dr rhs, H.dropColumns dr rhs) where dr = cols θ `div` 2

-- | Move the centre to the site at position p, by one `step` for each site
--   on the way.
moveCenter :: Int -> MPS -> MPS
moveCenter p ψ
  | c < p     = moveCenter p (step c     (c+1) ψ)
  | c > p     = moveCenter p (step (c-1) (c-1) ψ)
  | otherwise = ψ
  where c = center_site ψ

-- | `moveCenter` outside a run, with its profile.
moveCenterToPhys :: Int -> MPS -> (MPS, Profile)
moveCenterToPhys p = profiled (moveCenter p)

-- | Compress the sites l..r: bring them to canonical form with the centre at
--   site r, and the bond dimensions between them down to the Schmidt ranks.
--   The sites before site l must be left-canonical and the sites after
--   site r right-canonical. The sites l..r may be anything, as they are
--   after `stack` has stacked the sites of two states.
--
--   Two sweeps. The first takes a step on every pair from the last to the
--   first and gives Σ to the left site, so that the sites l+1..r become
--   right-canonical and site l the centre. From then on the singular values
--   of a step on the centre are the Schmidt coefficients of the state. The
--   second sweep moves the centre from site l to site r with the state's
--   configuration, so that it keeps the largest Schmidt coefficients and its
--   discarded weight is the squared error of each cut.
--
--   The first sweep is exact with `tol = 0`: its singular values are no
--   Schmidt coefficients, and no threshold applies to them. It counts as
--   decompositions, and not towards `maxBondDim`, which is the largest bond
--   dimension that a decomposition of the state's configuration has kept.
--
--   A single truncating sweep over stacked sites cuts against bases that are
--   not orthonormal. It leaves bond dimensions that the state does not need,
--   and under `maxBond` it can discard most of a state that fits the bound:
--   the Fourier transform of a basis state under `maxBond = 1` lost 15/16 of
--   its norm at six qubits.
compress :: (Int, Int) -> MPS -> MPS
compress (l, r) ψ
  | r <= l    = ψ
  | otherwise = foldl' (\φ j -> step j (j+1) φ) canonical [l .. r-1]
  where
    exact     = ψ { cfg = (cfg ψ) { trunc = Exact, tol = 0 } }
    swept     = foldl' (\φ j -> step (j-1) (j-1) φ) exact [r, r-1 .. l+1]
    canonical = swept { cfg     = cfg ψ
                      , profile = (profile swept) { maxBondDim = maxBondDim (profile ψ) } }


--------------------------------------------------------------------------------
-- Sums
--------------------------------------------------------------------------------

-- | The sites of the sum of two chains that have the same sites outside the
--   sites l..r. At the sites l..r the matrices of the two are placed
--
--   >  [ A ]      [ A  0 ]      [ A  B ]
--   >  [ B ]      [ 0  B ]
--
--   at site l, at the sites between and at site r, and they are added if l
--   and r are one site. The matrix product for a bit string then holds the
--   product of the A and that of the B in separate blocks, and site r adds
--   the two. The bond dimensions between the sites l..r add.
stack :: (Int, Int) -> Vector Site -> Vector Site -> Vector Site
stack (l, r) as bs = V.imap site as
  where
    site p a
      | p < l || p > r = a
      | otherwise      = Site (place (a0 a) (a0 b)) (place (a1 a) (a1 b))
      where
        b = bs ! p
        place | l == r    = (+)
              | p == l    = (===)
              | p == r    = (|||)
              | otherwise = \x y -> diagBlock [x, y]

-- | Multiply the site at position p by the scalar of the state, which
--   becomes 1.
absorbScalarAt :: Int -> MPS -> MPS
absorbScalarAt p m
  | scalar m == (1:+0) = m
  | p < 0 || p >= nSites m =
      error ("absorbScalarAt: site " ++ show p ++ " of " ++ show (nSites m))
  | otherwise =
      let c = scalar m
          s = sites m ! p
          s' = Site (c .* (a0 s)) (c .* (a1 s))
      in m { scalar = 1:+0, sites = sites m // [(p,s')] }

-- | The sum of two states that have the same sites outside the positions ps,
--   compressed. Its profile is that of both states and of the compression.
--   Without positions the two have the same sites and differ in their
--   scalars only, which are added.
--
--   The sites that are stacked and compressed are those from the first of
--   the positions to the last, and the sites from there to the centres of
--   the two states. Outside them the sum takes the sites of the first state.
--   These are left-canonical before and right-canonical after, as `compress`
--   requires, only if the centres of both states are among the sites
--   compressed. A stale centre would give wrong measurement probabilities
--   later, although the state would be right.
--
--   Two states whose qubits are in different orders are first brought to the
--   order of the qubits (`inQubitOrder`). This moves sites wherever a qubit
--   was out of place, so those sites are stacked and compressed too. States
--   in the same order keep it: a control under a pending `Permute`, as each
--   phase gate between `qft n` and its adjoint, compresses the sites of its
--   own qubits only.
--
--   A state with the scalar 0 is the zero vector, and the sum is the other
--   state.
addWithin :: [Int] -> MPS -> MPS -> MPS
addWithin ps x y
  | nSites x /= nSites y = error "addWithin: arity mismatch"
  | null ps        = x { scalar  = scalar x + scalar y
                       , profile = profile x <> profile y }
  | scalar x == 0  = y { profile = profile x <> profile y }
  | scalar y == 0  = x { profile = profile x <> profile y }
  | otherwise      = compress (l, r) stacked
  where
    ordered  = log2phys x == log2phys y
    (x', y') = if ordered then (x, y) else (inQubitOrder x, inQubitOrder y)
    moved    = if ordered then [] else misplaced x ++ misplaced y
    within   = ps ++ [center_site x, center_site y] ++ moved
    (l, r)   = (minimum within, maximum within)
    (xs, ys) = (absorbScalarAt l x', absorbScalarAt l y')
    stacked  = xs { scalar  = 1:+0
                  , sites   = stack (l, r) (sites xs) (sites ys)
                  , profile = profile x' <> profile y' }

-- | The sum x + y of two states that were computed from ψ and differ from it
--   only at the sites of the qubits qs. The two are stacked and compressed
--   from the first of those sites to the last (`addWithin`). The sites are
--   those of the qubits in ψ. Without qubits x and y differ in their scalars
--   only.
sumOn :: MPS -> [Int] -> MPS -> MPS -> MPS
sumOn ψ qs x y = countingOnce ψ (addWithin (map (siteOf ψ) qs) x y)

-- | A state computed from two states that both carry the profile of ψ, with
--   that profile counted once.
--
--   The two terms of a sum were computed from ψ, and the decompositions that
--   made ψ were done once. The profile of the sum is therefore that of both
--   terms and of the compression, less that of ψ. The count of
--   decompositions and the largest bond dimension are exact, and the two
--   weights are exact up to the rounding of the subtraction.
countingOnce :: MPS -> MPS -> MPS
countingOnce ψ s = s { profile = Profile (n - n') b (w - w') (e - e') }
  where
    Profile n  b w  e  = profile s
    Profile n' _ w' e' = profile ψ

-- | The sum of two states, which may differ at every site.
addMPS :: MPS -> MPS -> (MPS, Profile)
addMPS ψ φ = atRest (addWithin [0 .. nSites ψ - 1] (fresh ψ) (fresh φ))


--------------------------------------------------------------------------------
-- The order of the qubits
--------------------------------------------------------------------------------

invertVec :: Vector Int -> Vector Int
invertVec v =
  let n = V.length v
  in  (V.replicate n 0) // [ (p,q) | (q,p) <- zip [0..] (V.toList v) ]

-- | `Permute ks` on the qubits k, k+1, …: qubit k+i of the result is the
--   qubit k+kᵢ of the state. Only the record of the order changes.
permute :: HasCallStack => Int -> [Int] -> MPS -> MPS
permute k ks ψ = ψ { log2phys = order, phys2log = invertVec order }
  where
    order = log2phys ψ // [ (k+i, siteOf ψ (k+j)) | (i, j) <- zip [0..] ks ]

-- | The positions of the sites that do not hold the qubit of their position.
--   `inQubitOrder` changes sites between the first and the last of them
--   only.
misplaced :: MPS -> [Int]
misplaced ψ = [ p | p <- [0 .. nSites ψ - 1], phys2log ψ ! p /= p ]

-- | Exchange the sites at the positions j and j+1, with the qubits that they
--   hold. The centre is moved to site j first and ends at site j+1: this is
--   a `step` on Θ with its two bits exchanged, which is a valid step only
--   with the centre in the pair.
--
--   TODO: This can be done cheaper by QR-decomposition.
--         If inv(p) is quadratic, we can reduce to O(n^2) QR's and O(n) SVD's.
swapSites :: Int -> MPS -> MPS
swapSites j ψ0
  | j < 0 || j+1 >= nSites ψ0 =
      error ("swapSites: index " ++ show j ++ " of " ++ show (nSites ψ0) ++ " sites")
  | otherwise =
      (stepWith exchangeBits j (j+1) ψ)
        { log2phys = log2phys ψ // [(qa, j+1), (qb, j)]
        , phys2log = phys2log ψ // [(j, qb), (j+1, qa)] }
  where
    ψ        = moveCenter j ψ0
    (qa, qb) = (phys2log ψ ! j, phys2log ψ ! (j+1))

-- | Θ with the bits of its two sites exchanged: the blocks B⁰A¹ and B¹A⁰
--   change places.
exchangeBits :: CMat -> CMat
exchangeBits θ = H.fromBlocks [[block 0 0, block 1 0],
                               [block 0 1, block 1 1]]
  where
    (dl, dr)  = (rows θ `div` 2, cols θ `div` 2)
    block s t = subMatrix (s*dl, t*dr) (dl, dr) θ

-- | The state with its sites in the order of the qubits, by exchanges of
--   neighbouring sites: inv(p) of them for the permutation p of the sites,
--   each with a decomposition, so O(n² χ³) in the worst case. This is needed
--   before two states in different orders are added.
inQubitOrder :: MPS -> MPS
inQubitOrder ψ = sorted { log2phys = order, phys2log = order }
  where
    sorted = foldl' (flip swapSites) ψ (permutationSwaps (phys2log ψ))
    order  = V.generate (nSites ψ) id


--------------------------------------------------------------------------------
-- States as vectors: tensor product, sum, inner product
--------------------------------------------------------------------------------

-- | The tensor product a ⊗ b: the chain of a followed by that of b. The
--   centres are moved to the last site of a and the first of b, and one step
--   on these two sites leaves one centre.
tensorMPS :: MPS -> MPS -> (MPS, Profile)
tensorMPS x y
  | na == 0   = (scale (scalar a) b { cfg = cfg' }, mempty)
  | nb == 0   = (scale (scalar b) a { cfg = cfg' }, mempty)
  | otherwise = atRest (step (na-1) na joined)
  where
    (a, b)   = (fresh x, fresh y)
    (na, nb) = (nSites a, nSites b)
    (a', b') = (moveCenter (na-1) a, moveCenter 0 b)
    order    = V.generate (na+nb) $ \q -> if q < na then log2phys a ! q else na + log2phys b ! (q-na)
    joined   = MPS { scalar      = scalar a * scalar b
                   , sites       = sites a' V.++ sites b'
                   , center_site = na-1
                   , log2phys    = order
                   , phys2log    = invertVec order
                   , cfg         = cfg'
                   , profile     = profile a' <> profile b' }
    cfg'     = truncMax (cfg a) (cfg b)

instance HasTensorProduct MPS where (⊗) a b = fst (tensorMPS a b)

-- | The inner product ⟨x|y⟩, by a fold over the sites from the first to the
--   last. Two states in different orders are first brought to the order of
--   the qubits.
innerMPS :: HasCallStack => MPS -> MPS -> ComplexT
innerMPS x0 y0
  | nSites x0 /= nSites y0 = error "innerMPS: arity mismatch"
  | otherwise              = conjugate (scalar x) * scalar y * (e0 `atIndex` (0,0))
  where
    (x, y) | log2phys x0 == log2phys y0 = (x0, y0)
           | otherwise                  = (inQubitOrder x0, inQubitOrder y0)
    e0 = foldl' fold ((1><1) [1:+0]) [0 .. nSites x - 1]
    -- e is Σ v_y v_x† over the bits of the sites before site p, where v_x
    -- and v_y are the products of the matrices that those bits select in x
    -- and in y: column vectors at the bond before the site. The matrices of
    -- a site map the bond before it to the bond after it, so site p takes e
    -- to Σ_s y_s · e · x_s†, the same sum at the bond after the site.
    fold e p =
      let Site xa0 xa1 = sites x ! p
          Site ya0 ya1 = sites y ! p
          term xs ys = ys .*. e .*. tr xs
      in term xa0 ya0 + term xa1 ya1

-- | States form a vector space. The class methods return no profile; call
--   `addMPS` or `tensorMPS` where the statistics matter.
instance HilbertSpace MPS where
  type Realnum MPS = Double
  type Scalar  MPS = ComplexT

  (.*) c ψ = scale c ψ
  (.+) ψ φ = fst (addMPS ψ φ)
  (.-) ψ φ = fst (addMPS ψ (((-1):+0) .* φ))

  inner = innerMPS
  normalize ψ = let
     nrm = norm ψ
    in
      if nrm < tol (cfg ψ) then ψ else ((1/nrm):+0) .* ψ


--------------------------------------------------------------------------------
-- Measurement and sampling
--------------------------------------------------------------------------------

frob2 :: CMat -> Double
frob2 x =
  let v = H.flatten x
  in realPart $ dot v v -- Hmatrix conjugates left argument to dot

zeros_like :: CMat -> CMat
zeros_like x = H.konst (0:+0) (rows x, cols x)

measure1 :: HasCallStack => (MPS, Outcomes, RNG) -> Int -> (MPS, Outcomes, RNG)
measure1 acc k = fst (measure1Profiled acc k)

-- | Measure qubit k: move the centre to its site, read the two probabilities
--   from the two matrices of the centre, and keep the matrix of the outcome,
--   normalized. The profile is that of the move, whose decompositions can
--   truncate under `Truncate`.
measure1Profiled :: HasCallStack
                 => (MPS, Outcomes, RNG) -> Int -> ((MPS, Outcomes, RNG), Profile)
measure1Profiled (st, outs, u:us) k =
  let
      p   = siteOf st k
      (st1, prof) = moveCenterToPhys p st
      Site x0 x1 = sites st1 ! p
      s2  = let a = magnitude (scalar st1) in a*a
      p0  = s2 * frob2 x0
      p1  = s2 * frob2 x1
      tot = p0 + p1
  in if tot < (tol $ cfg st) then error ("measure1: prob~0 measuring qubit " ++ show k) else
     let b    = (u*tot >= p0)
         pb   = if b then p1 else p0
         inv  = (1 / sqrt pb) :+ 0
         y0   = if b then zeros_like x0 else inv .* x0
         y1   = if b then inv .* x1 else zeros_like x1
         st2  = st1 { sites = sites st1 // [(p, Site y0 y1)] }
     in ((st2, Bit b : outs, us), prof)
measure1Profiled (_,_,[]) _ = error "measure1: empty RNG"

-- | Sample a computational-basis outcome for *every* qubit without producing a
--   post-measurement state. Uses the Ferris--Vidal perfect-sampling recurrence:
--   given a mixed-canonical MPS at center @c@, sweep right from @c@ to @n-1@
--   maintaining a running matrix product @B@ as the left boundary, then sweep
--   left from @c-1@ to @0@ where the boundary has collapsed to a vector. No
--   SVDs; matmul for the right sweep, matvec for the left sweep. @B@ has a
--   column for each value of the bond before the centre, and each site of
--   the right sweep multiplies it from the left.
--   Outcomes are returned head-most-recent, matching @Measure [0..n-1]@:
--   @outs = [b_0, b_1, ..., b_{n-1}]@ with @b_0@ at the head (last bit
--   processed by the @reverse ks@ fold).
sampleAll :: HasCallStack => MPS -> RNG -> (Outcomes, RNG)
sampleAll psi rng0
  | n == 0    = ([], rng0)
  | otherwise =
      let chiC  = cols (a0 (sites psi ! c))
          bInit = H.complex (H.ident chiC :: H.Matrix Double) :: CMat
          (bEnd, rng1, rightPairs) =
            foldl' rightStep (bInit, rng0, []) [c .. n-1]
          vInit = H.flatten bEnd
          (_v,   rng2, leftPairs)  =
            foldl' leftStep  (vInit, rng1, []) [c-1, c-2 .. 0]
          bits = V.replicate n 0 // (rightPairs ++ leftPairs)
          outs = [ bits ! k | k <- [0 .. n-1] ]
      in (outs, rng2)
  where
    n     = nSites psi
    c     = center_site psi
    tolP  = tol (cfg psi)

    rightStep :: (CMat, RNG, [(Int,Bit)]) -> Int
              -> (CMat, RNG, [(Int,Bit)])
    rightStep (_, [], _)     _ = error "sampleAll: empty RNG"
    rightStep (b, r:rs, acc) p =
      let Site x0 x1 = sites psi ! p
          m0  = x0 .*. b
          m1  = x1 .*. b
          w0  = frob2 m0
          w1  = frob2 m1
          tot = w0 + w1
      in if tot < tolP
           then error "sampleAll: prob ~ 0"
           else let bit = r * tot >= w0
                    b'  = if bit then m1 else m0
                    q   = phys2log psi ! p
                in (b', rs, (q, Bit bit) : acc)

    leftStep :: (CVec, RNG, [(Int,Bit)]) -> Int
             -> (CVec, RNG, [(Int,Bit)])
    leftStep (_, [], _)     _ = error "sampleAll: empty RNG"
    leftStep (v, r:rs, acc) p =
      let Site x0 x1 = sites psi ! p
          u0  = v <# x0
          u1  = v <# x1
          w0  = realPart (dot u0 u0)   -- dot conjugates left arg => ‖u‖²
          w1  = realPart (dot u1 u1)
          tot = w0 + w1
      in if tot < tolP
           then error "sampleAll: prob ~ 0"
           else let bit = r * tot >= w0
                    v'  = if bit then u1 else u0
                    q   = phys2log psi ! p
                in (v', rs, (q, Bit bit) : acc)


--------------------------------------------------------------------------------
-- Conversions
--------------------------------------------------------------------------------

-- beam-search sparse extraction (fast for low-entanglement states)
toSparseMat :: Double -> Int -> MPS -> SparseMat
toSparseMat eps maxTerms t0 =
  let mps  = fst (moveCenterToPhys 0 t0) -- ensures partial path amplitudes are strict bounds (yielding exact largest amplitudes)
      n    = nSites mps
      dim  = 2^(fromIntegral n :: Integer)
      eps2 = eps * eps

      step1 :: [(Integer, CVec)] -> Int -> [(Integer, CVec)]
      step1 states p =
        let Site x0 x1 = sites mps ! p
            q          = phys2log mps ! p
            bitpos     = (n - 1) - q
            branches   = [(0, x0), (1, x1)] :: [(Integer,CMat)]

            extend1
              :: (Integer, CMat)
              -> (Integer, CVec)
              -> PriorityQ.MinPQueue Double (Integer, CVec)
              -> PriorityQ.MinPQueue Double (Integer, CVec)
            extend1 (s,a) (!idx,!v) beam0 =
              let !v' = a #> v
                  !w2 = realPart $ dot v' v'
              in  if w2 <= eps2
                    then beam0 -- Continuing on this path cannot yield amplitude larger than eps2
                    else let !idx' = idx .|. (s `shiftL` bitpos)   -- Feasible candidate:
                         in  pushTopK maxTerms w2 (idx', v') beam0 -- push to top-k priority queue

            extendState
              :: PriorityQ.MinPQueue Double (Integer, CVec)
              -> (Integer, CVec)
              -> PriorityQ.MinPQueue Double (Integer, CVec)
            extendState beam0 st = foldl' (\b br -> extend1 br st b) beam0 branches

            beam = foldl' extendState PriorityQ.empty states
        in  map snd (PriorityQ.toDescList beam)

      finals = -- Branch and bound on path through sites from left to right
        foldl' step1 [(0 :: Integer, H.fromList [scalar mps])] [0 .. n-1]

      nz = [ ((i,0), v `atIndex` 0) | (i,v) <- finals ]
  in SparseMat ((dim,1), nz)


-- | Beam width for the default sparse extraction: keep at most this many
--   basis states. Amplitudes beyond the beam are dropped silently, so `to` is
--   only faithful for states with at most this many significant amplitudes.
defaultSparseTerms :: Int
defaultSparseTerms = 100

instance Convertible MPS SparseMat where
  to   mps = toSparseMat (tol $ cfg mps) defaultSparseTerms mps
  from = \sm ->
    let (SparseMat ((m,_), nonzeros)) = sm
        n = integerlog2 m
        kets = [ a .* ket (toBits' n k) | ((k,_),a) <- nonzeros ] :: [MPS]
    in case kets of
         [] -> error "fromSparseMat: empty"
         (x:xs) -> foldl' (.+) x xs


instance Convertible MPS CMat where
  to   = mpsToDenseVec
  from psimat =
    let psi_sparse = MS.sparseMat psimat
    in from psi_sparse :: MPS

-- | Contract an MPS into a dense (2^n × 1) column vector, indexed by logical bits MSB-first
--   (matching QPP.Semantics.Matrix's ket convention). Faithfully reflects the MPS's stored
--   amplitudes — does not modify the MPS or add any truncation beyond what is already in it.
--   O(2^n · χ²); intended for small n.
mpsToDenseVec :: MPS -> CMat
mpsToDenseVec mps =
  let n = nSites mps
      fold !t p =
        let Site x0 x1 = sites mps ! p
            t0 = t .*. x0
            t1 = t .*. x1
        in t0 H.=== t1
      vPhys = H.scale (scalar mps) $
                foldl' fold ((1><1) [1:+0]) [n-1, n-2 .. 0]
      l2p   = log2phys mps
      logToPhys !iLog = foldl' (.|.) 0
        [ if testBit iLog (n-1-q) then 1 `shiftL` (n-1-(l2p ! q)) else 0
        | q <- [0..n-1] ]
      dim   = pow2 n
  in H.asColumn $ H.fromList
       [ vPhys `atIndex` (logToPhys iLog, 0) | iLog <- [0 .. dim-1] ]
