-- | Applications of `Programs.QFT` and `Programs.RepeaterProtocol`, each with
--   the answer that the theory gives. `HurgTest` runs them.
module HurgApplications (Application(..), applications, large, largeClifford) where

import QPP
import QPP.Util (toBits')
import Programs.QFT (qft)
import qualified Programs.QFTBalanced as Balanced
import Programs.QuantumAdder
import Programs.RepeaterProtocol

import Data.Complex (cis, magnitude)
import qualified Data.Map.Strict as M

-- | A program, and the probability of each value of its last measurement. The
--   outcomes of earlier measurements are not part of the answer.
data Application = Application { title :: String, program :: Program, answer :: M.Map Outcomes Double }

-- | Small enough to follow every outcome of every measurement.
applications :: [Application]
applications =
  [ undone 4 11, period 5 2 3, orderOf7, exactPhase 4 11, phaseOfOneThird 4
  , constants, sums "addRegister" addRegister, sums "addRegister'" addRegister', multiples 3 4 5 ]
  ++ [ chain l basis | l <- [1 .. 4], basis <- bases ]
  ++ [ chsh 3 a b | a <- [0, 1/2], b <- [1/4, -1/4] ]
  ++ [ sentQubit 3, sentFourier 2 1 2, sentFourier 3 0 5 ]

-- | Larger ones, for a simulator.
large :: [Application]
large = [ undone 10 777, exactPhase 8 201, registers 6 6 45 27, sentFourier 3 1 5 ]

-- | Clifford circuits, which a stabilizer simulator runs at any size. A chain of
--   49 links takes the 98 qubits of Helios. The message of 6 qubits takes the 38
--   qubits of exercises/TestRepeater.hs.
largeClifford :: [Application]
largeClifford = [ chain 49 basis | basis <- bases ] ++ [ sentGHZ 6 10 0b101101 ]

--------------------------------------------------------------------------------
-- The Fourier transform
--------------------------------------------------------------------------------

-- | The two versions of the transform are the same operator.
undone :: Nat -> Integer -> Application
undone n j = Application ("Fourier transform on " ++ show n ++ " qubits, undone")
  [ Initialize [0 .. n-1] (toBits' n j), Unitary (qft n), Unitary (adj (Balanced.qft n)), Measure [0 .. n-1] ]
  (surely (toBits' n j))

-- | The numbers x with x mod 2^m = s have period 2^m, so their transform
--   consists of the multiples of 2^(n-m).
period :: Nat -> Nat -> Integer -> Application
period n m s = Application ("period " ++ show (2^m :: Integer))
  [ Initialize [n-m .. n-1] (toBits' m s), Unitary (hadamards (n-m) @> m), Unitary (qft n), Measure [0 .. n-1] ]
  (evenly [ toBits' n (k * 2^(n-m)) | k <- [0 .. 2^m - 1 :: Integer] ])

-- | Phase estimation: from an eigenstate of u with eigenvalue e^{2πiφ} on the
--   last wires, the first t wires become the t bits of φ after the point.
estimatePhase :: Nat -> QOp -> QOp
estimatePhase t u = (adj (qft t) @> m) ∘ foldr (∘) (Id (t+m)) powers ∘ (hadamards t @> m)
  where
    m      = op_qubits u
    powers = [ j <@ C ((t-j-1) <@ foldr (∘) (Id m) (replicate (2^(t-j-1)) u)) | j <- [0 .. t-1] ]

exactPhase :: Nat -> Integer -> Application
exactPhase t k = Application ("phase " ++ show k ++ "/2^" ++ show t)
  [ Initialize [t] [1], Unitary (estimatePhase t (C (Phase (2 * fromIntegral k / 2^t)))), Measure [0 .. t-1] ]
  (surely (toBits' t k))

-- | A phase that t bits cannot express: k has probability |2^-t Σ_j e^{2πij(1/3 - k/2^t)}|².
phaseOfOneThird :: Nat -> Application
phaseOfOneThird t = Application "phase 1/3"
  [ Initialize [t] [1], Unitary (estimatePhase t (C (Phase (2/3)))), Measure [0 .. t-1] ]
  (M.fromList [ (toBits' t k, (magnitude (sum [ cis (2*pi * j * (1/3 - fromIntegral k / size)) | j <- [0 .. size-1] ]) / size) ^ (2::Int))
              | k <- [0 .. 2^t - 1 :: Integer] ])
  where size = 2^t :: Double

-- | The quantum part of factoring 15. The powers of 7 modulo 15 are 1, 7, 4, 13,
--   1, …: the order is 4, so the phases are the multiples of 1/4. Multiplying by
--   8 moves each bit one place down, and 7x = 15 - 8x modulo 15.
orderOf7 :: Application
orderOf7 = Application "order of 7 modulo 15"
  [ Initialize [3 .. 6] (toBits' 4 (1 :: Integer)), Unitary (estimatePhase 3 times7), Measure [0 .. 2] ]
  (evenly [ toBits' 3 (2*k) | k <- [0 .. 3 :: Integer] ])
  where times7 = (X ⊗ X ⊗ X ⊗ X) ∘ Permute [3,0,1,2]

-- | 11 + 5 - 3 - 6 = 7.
constants :: Application
constants = Application "sum of constants"
  [ Initialize [0 .. 3] (toBits' 4 (11 :: Integer)), Unitary (addConstant 4 5), Unitary (addConstant' 4 (-3))
  , Unitary (adj (addConstant 4 6)), Measure [0 .. 3] ]
  (surely (toBits' 4 (7 :: Integer)))

-- | All sums x + a modulo 8 at once, for x < 8 and a < 4. The first three wires
--   keep a copy of x.
sums :: String -> (Nat -> Nat -> QOp) -> Application
sums name add = Application ("all sums, " ++ name)
  [ Unitary (hadamards 5 @> 3), Unitary (foldr (∘) (Id 8) [ i <@ C (4 <@ X) @> (2-i) | i <- [0 .. 2] ])
  , Unitary (3 <@ add 2 3), Measure [0 .. 7] ]
  (evenly [ toBits' 3 x ++ toBits' 2 a ++ toBits' 3 ((x + a) `mod` 8) | x <- [0 .. 7], a <- [0 .. 3 :: Integer] ])

registers :: Nat -> Nat -> Integer -> Integer -> Application
registers na nx a x = Application (show a ++ " + " ++ show x)
  [ Initialize [0 .. na+nx-1] (toBits' na a ++ toBits' nx x), Unitary (addRegister na nx), Measure [0 .. na+nx-1] ]
  (surely (toBits' na a ++ toBits' nx ((a + x) `mod` 2^nx)))

-- | All multiples c x modulo 2^ny at once: each bit of x controls an addition.
multiples :: Nat -> Nat -> Integer -> Application
multiples nx ny c = Application ("multiples of " ++ show c)
  [ Unitary (hadamards nx @> ny)
  , Unitary (foldr (∘) (Id (nx+ny)) [ j <@ C (k <@ addConstant ny (c * 2^k)) | j <- [0 .. nx-1], let k = nx-j-1 ])
  , Measure [0 .. nx+ny-1] ]
  (evenly [ toBits' nx x ++ toBits' ny (c * x `mod` 2^ny) | x <- [0 .. 2^nx - 1] ])

--------------------------------------------------------------------------------
-- The repeater
--------------------------------------------------------------------------------

-- | A chain of l links turns 2l qubits into one Bell pair, on the first and the
--   last wire. The two ends are then turned by u and v, and measured.
ends :: Nat -> QOp -> QOp -> Program
ends l u v = repeater n [0, 2 .. n-2] [1, 3 .. n-1] ++ [ Unitary (u ⊗ Id (n-2) ⊗ v), Measure [0, n-1] ]
  where n = 2*l

-- | The Bell pair is the one state with X ⊗ X = 1, Y ⊗ Y = -1 and Z ⊗ Z = 1.
chain :: Nat -> (String, QOp, [Outcomes]) -> Application
chain l (axis, toZ, outcomes) =
  Application ("chain of " ++ show l ++ " links, " ++ axis ++ " at both ends") (ends l toZ toZ) (evenly outcomes)

-- | An axis, the operator that turns it to Z, and the outcomes of a Bell pair.
bases :: [(String, QOp, [Outcomes])]
bases = [ ("X", H, [[0,0], [1,1]]), ("Y", R X (1/2), [[0,1], [1,0]]), ("Z", I, [[0,0], [1,1]]) ]

-- | One setting of the CHSH game: the ends are measured along axes at the angles
--   a and b, in units of π, from Z towards X. They agree with probability
--   cos²(π(a-b)/2). No classical strategy reaches this for all four settings.
chsh :: Nat -> Rational -> Rational -> Application
chsh l a b = Application ("CHSH game, angles " ++ angle a ++ " and " ++ angle b)
  (ends l (R Y (-a)) (R Y (-b)))
  (M.fromList [ ([i, j], (if i == j then agree else 1 - agree) / 2) | i <- [0, 1], j <- [0, 1] ])
  where
    agree   = cos (pi * fromRational (a - b) / 2) ^ (2 :: Int)
    angle t = show (fromRational t :: Double)

-- | A qubit teleported over a chain, and turned back at the other end.
sentQubit :: Nat -> Application
sentQubit l = Application ("a qubit sent over " ++ show l ++ " links")
  ( repeater n [1, 3 .. n-2] [2, 4 .. n-1]
    ++ Unitary (u @> (n-1)) : teleport n 0 1 (n-1) ++ [ Unitary ((n-1) <@ adj u), Measure [n-1] ] )
  (surely [0])
  where
    n = 2*l + 1
    u = R Z (1/5) ∘ R Y (1/3)

-- | The state u|j⟩ of m qubits, teleported over l+1 links, and turned back by u†.
--   All m Bell pairs use the same qubits between the ends.
sent :: String -> (Nat -> QOp) -> Nat -> Nat -> Integer -> Application
sent name u m l j = Application (name ++ " on " ++ show m ++ " qubits, undone " ++ show (l+1) ++ " links away")
  ( multiqubitRepeater n sources between targets
    ++ [ Initialize message (toBits' m j), Unitary (u m @> (n-m)) ]
    ++ multiqubitTeleport n message sources targets
    ++ [ Unitary ((n-m) <@ adj (u m)), Measure targets ] )
  (surely (toBits' m j))
  where
    n       = 3*m + 2*l
    message = [0 .. m-1]
    sources = [m .. 2*m-1]
    between = [2*m .. 2*(m+l)-1]
    targets = [n-m .. n-1]

sentFourier, sentGHZ :: Nat -> Nat -> Integer -> Application
sentFourier = sent "Fourier transform" qft
sentGHZ     = sent "GHZ state" ghz

--------------------------------------------------------------------------------
-- Parts
--------------------------------------------------------------------------------

hadamards :: Nat -> QOp
hadamards n = foldr (⊗) One (replicate n H)

-- | |0…0⟩ ↦ (|0…0⟩ + |1…1⟩)/√2
ghz :: Nat -> QOp
ghz n = foldr (∘) (H @> (n-1)) [ i <@ C X @> (n-i-2) | i <- [n-2, n-3 .. 0] ]

surely :: Outcomes -> M.Map Outcomes Double
surely os = M.singleton os 1

evenly :: [Outcomes] -> M.Map Outcomes Double
evenly oss = M.fromList [ (os, 1 / fromIntegral (length oss)) | os <- oss ]
