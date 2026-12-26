-- | A Bell pair in the emulator of Quantinuum's machines.
--
--   >  cabal run InstallEmulator      -- once
--   >  cabal run Emulation
--
--   or, to try other programs, `cabal repl Emulation` and then
--
--   >  emulate 1000 bell
module Main where

import QPP
import QPP.Hurg.Emulate

bell :: Program
bell = [Unitary (C X ∘ (H ⊗ I)), Measure [0,1]]

-- | How many of 1000 runs gave each list of outcomes.
main :: IO ()
main = emulate 1000 bell >>= print
