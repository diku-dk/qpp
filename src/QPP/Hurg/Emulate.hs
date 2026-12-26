-- | Programs run in Selene, the emulator of Quantinuum's machines.
--
--   >  emulate 1000 [ Unitary (C X ∘ (H ⊗ I)), Measure [0,1] ]
--
--   gives @fromList [([0,0],493),([1,1],507)]@. The emulator has no noise. It is
--   installed once, with @cabal run InstallEmulator@.
module QPP.Hurg.Emulate (emulate, emulateWith, Simulator(..)) where

import Data.Char (digitToInt)
import qualified Data.Map.Strict as M

import QPP.Hurg (showHugr)
import QPP.Hurg.Selene (selene)
import QPP.Syntax

-- | What computes the quantum states. Quest stores the state vector. Stim takes
--   many more qubits, but only Clifford gates.
data Simulator = Quest | Stim deriving (Eq, Show)

-- | Run a program from the state |0…0⟩ the given number of times, and count how
--   often each list of outcomes occurs. The lists are those of `evalProg`. The
--   random seed is fixed, so the same call gives the same counts.
emulate :: Int -> Program -> IO (M.Map Outcomes Int)
emulate = emulateWith Quest

emulateWith :: Simulator -> Int -> Program -> IO (M.Map Outcomes Int)
emulateWith simulator shots prog = do
  output <- selene [show shots, show simulator] (showHugr prog)
  pure (M.fromList [ (map bit (concat bits), read count) | count : bits <- map words (lines output) ])
  where bit = fromIntegral . digitToInt
