-- | Installs Quantinuum's emulator for `QPP.Hurg.Emulate`. This is done once:
--
--   >  cabal run InstallEmulator
--
--   It uses the Python that is found as python3. To use another one, name it:
--
--   >  QPP_PYTHON=/path/to/python3.12 cabal run InstallEmulator
module Main where

import QPP.Hurg.Selene (install)

main :: IO ()
main = install
