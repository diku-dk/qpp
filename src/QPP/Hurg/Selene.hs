{-# LANGUAGE TemplateHaskell #-}
-- | The Python side of `QPP.Hurg.Emulate`: how Quantinuum's emulator Selene is
--   found, installed and called. All that concerns Python, processes and files
--   is here and in python/emulator.py.
--
--   The emulator is run by the first Python that has it: the one that the
--   environment variable QPP_PYTHON names, or else the one that `install` makes
--   in the folder ~/.cache/qpp. Nothing is kept outside this folder.
module QPP.Hurg.Selene (selene, install, isInstalled) where

import Control.Exception (ErrorCall(..), onException, throwIO)
import Control.Monad (filterM)
import Data.Foldable (toList)
import Data.Maybe (isJust, listToMaybe)
import GHC.IO.Handle.Lock (LockMode(..), hTryLock)
import Language.Haskell.TH (runIO, stringE)
import Language.Haskell.TH.Syntax (addDependentFile)
import System.Directory
import System.Environment (lookupEnv)
import System.Exit (ExitCode(..))
import System.FilePath ((</>))
import System.IO (IOMode(..), withFile)
import System.IO.Error (catchIOError)
import System.Info (os)
import System.Process (callProcess, readProcess, readProcessWithExitCode)

-- | What the emulator prints for a HUGR program. The arguments are the number of
--   shots and the simulator. Error messages of the emulator go to the terminal.
selene :: [String] -> String -> IO String
selene arguments hugr = findSelene >>= \case
  Nothing     -> failed "Quantinuum's emulator is not installed. To install it: cabal run InstallEmulator"
  Just python -> readProcess python (script "run" arguments) hugr
                   `catchIOError` \_ -> failed "Quantinuum's emulator failed, with the message above."

isInstalled :: IO Bool
isInstalled = isJust <$> findSelene

findSelene :: IO (Maybe FilePath)
findSelene = do
  chosen <- lookupEnv "QPP_PYTHON"
  own    <- (\qpp -> pythonIn (qpp </> "selene")) <$> folder
  listToMaybe <$> filterM (`succeeds` script "check" []) (toList chosen ++ [own])

-- | Install the emulator, in a virtual environment. It gets its final name when it
--   is complete, so that an interrupted installation is never used.
install :: IO ()
install = findSelene >>= \case
  Just python -> putStrLn ("The emulator is already installed for " ++ python)
  Nothing     -> do
    python <- findPython
    qpp    <- folder
    let part = qpp </> "selene.part"
    putStrLn ("Installing Quantinuum's emulator in " ++ qpp ++ ". This takes 900 MB.")
    createDirectoryIfMissing True qpp
    alone (qpp </> "lock") $ do
      removePathForcibly part
      (call python ["-I", "-m", "venv", part] >> call (pythonIn part) (script "install" []))
        `onException` removePathForcibly part
      removePathForcibly (qpp </> "selene")
      renameDirectory part (qpp </> "selene")
    putStrLn ("Installed. To remove the emulator, delete the folder " ++ qpp)

-- | The Python to install with: the one that QPP_PYTHON names, or else the first
--   of the usual ones that is recent enough for the emulator.
findPython :: IO FilePath
findPython = do
  chosen <- lookupEnv "QPP_PYTHON"
  recent <- filterM (`succeeds` ["-c", "import sys; sys.exit(sys.version_info < (3, 10))"]) (maybe usual pure chosen)
  case recent of
    python : _ -> pure python
    []         -> failed ("The emulator needs Python 3.10 or later, which is not found as "
                          ++ maybe "python3. Install it, or name it in the variable QPP_PYTHON." ("QPP_PYTHON=" ++) chosen)
  where usual = ["python3", "python", "python3.13", "python3.12", "python3.11", "python3.10"]

-- | QPP's folder. On Windows, too, it is not in AppData: a Python from the
--   Microsoft Store writes to another place when it is told to write there.
folder :: IO FilePath
folder = (\home -> home </> ".cache" </> "qpp") <$> getHomeDirectory

-- | The Python of a virtual environment.
pythonIn :: FilePath -> FilePath
pythonIn environment
  | os == "mingw32" = environment </> "Scripts" </> "python.exe"
  | otherwise       = environment </> "bin" </> "python"

-- | The arguments with which Python runs a command of python/emulator.py. The
--   text of that file is part of this module, so that a compiled program works
--   in any folder. With -I, Python imports no files from the current folder.
script :: String -> [String] -> [String]
script command arguments = ["-I", "-c", text, command] ++ arguments
  where text = $(let file = "python/emulator.py" in addDependentFile file >> runIO (readFile file) >>= stringE)

succeeds :: FilePath -> [String] -> IO Bool
succeeds program arguments =
  ((\(exit, _, _) -> exit == ExitSuccess) <$> readProcessWithExitCode program arguments "")
    `catchIOError` \_ -> pure False      -- there is no such program

-- | Run a program that shows its output and its errors on the terminal.
call :: FilePath -> [String] -> IO ()
call program arguments = callProcess program arguments
  `catchIOError` \_ -> failed "The emulator was not installed, for the reason above."

-- | Do something that no other process does at the same time. The lock ends with
--   the process, even if that is killed.
alone :: FilePath -> IO a -> IO a
alone lock action = withFile lock WriteMode $ \handle -> do
  free <- hTryLock handle ExclusiveLock
  if free then action else failed "Another installation is running."

failed :: String -> IO a
failed = throwIO . ErrorCall
