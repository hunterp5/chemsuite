# This file is part of chemsuite.
# Copyright (C) 2026 Hunter Picard
#
# chemsuite is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# chemsuite is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with chemsuite.  If not, see <https://www.gnu.org/licenses/>.
"""Where REINVENT's interpreter is, what it can generate, and the TOML it is given.

Two paths come from ``Settings ▸ External``: the Python of a native REINVENT environment
(``generate_python``) and, on Windows, the Python of one inside WSL (``generate_wsl_python``, a
Linux path). The native one is used when it is set; the WSL one otherwise. Neither is looked up on
``PATH``: the ``python`` there is almost never the REINVENT environment.

chemsuite writes every config itself, from the options a dialog collected — never a config editor
and never a text box of keys. Three things about that config were settled by measurement
(``docs/generate/phase0.md``) rather than by reading REINVENT's documentation:

- **Prior paths are absolute.** REINVENT's prior registry, which its README documents as
  dot-notation names, is unreachable: the config schema validates ``model_file`` as an existing
  file before the registry is consulted, so every key is rejected as missing (§2).
- **The schema forbids keys it does not know**, and REINVENT's own example configs do not
  validate against it, so the keys written here are only the ones a run was seen to accept (§3a).
- **Mol2Mol models reject ``randomize_smiles``** with a warning and carry on without it, so it is
  never written for a generator that was not trained with it (§4a).
"""

from __future__ import annotations

import json
import shutil
import sys
from dataclasses import dataclass, replace
from pathlib import Path

from chemsuite.core.jobs.lines import is_app_python
from chemsuite.core.settings import Settings
from chemsuite.core.wsl import linux_path, windows_to_wsl

PYTHON_TOOL = "generate_python"
WSL_TOOL = "generate_wsl_python"
#: Settings ▸ External ▸ REINVENT priors: the folder the prior files are kept in
PRIORS_TOOL = "generate_priors"
#: the interpreter paths, for the Test button's dispatch (the priors folder tests generically)
TOOLS = frozenset({PYTHON_TOOL, WSL_TOOL})
#: Settings ▸ External ▸ WSL: the wsl.exe that runs a WSL interpreter
WSL_EXE_TOOL = "wsl"

#: how a seed structure is marked up for the generators that need one
ATTACHMENT = "*"
WARHEAD_SEPARATOR = "|"


@dataclass(frozen=True)
class Interpreter:
    python: str
    wsl: bool = False  # a Linux path, run through wsl.exe
    launcher: str = "wsl.exe"  # the wsl.exe that runs it (a WSL interpreter only)


@dataclass(frozen=True)
class Generator:
    """One way of generating molecules, and what REINVENT needs to do it.

    *prior* is the file name inside the priors folder, not a path: it is joined to whichever
    folder is configured. *seeds* is how many marked-up parts a seed line carries — 0 for de novo,
    which takes no input at all.
    """

    key: str
    title: str
    prior: str
    #: what REINVENT calls the model this generator samples, so a chemist reading REINVENT's own
    #: documentation, configs or papers can tell which is which
    engine: str = ""
    seeds: int = 1
    #: the model was trained on randomized SMILES, so ``randomize_smiles`` may be written
    randomizes: bool = False
    #: ``sample_strategy`` and ``temperature`` apply (the transformer-style models)
    strategies: bool = False
    #: columns the run's CSV carries besides the SMILES, kept as the row's provenance
    provenance: tuple[str, ...] = ()

    @property
    def label(self) -> str:
        """How the generator is named wherever it is chosen: ``Analogs (Mol2Mol)``."""
        return f"{self.title} ({self.engine})" if self.engine else self.title


#: the four generators with a prior that Zenodo actually publishes, each one sampled in phase 0.
#: The five ``mol2mol_*_similarity`` priors REINVENT's examples name are not public (§2), so
#: Analogs uses the PubChem ECFP4 model, which phase 0 §4a verified samples usable analogs.
GENERATORS: tuple[Generator, ...] = (
    Generator(
        "analogs",
        "Analogs",
        "pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior",
        engine="Mol2Mol",
        seeds=1,
        strategies=True,
        provenance=("Input_SMILES", "Tanimoto"),
    ),
    Generator(
        "rgroups",
        "R-groups",
        "libinvent.prior",
        engine="LibInvent",
        seeds=1,
        randomizes=True,
        provenance=("Scaffold", "R-groups"),
    ),
    Generator(
        "linker",
        "Linker",
        "linkinvent.prior",
        engine="LinkInvent",
        seeds=2,
        randomizes=True,
        provenance=("Warheads", "Linker"),
    ),
    Generator(
        "denovo", "De novo", "reinvent_pubchem.prior", engine="Reinvent", seeds=0, randomizes=True
    ),
)
GENERATOR_BY_KEY = {item.key: item for item in GENERATORS}


def generator_for(key: str) -> Generator:
    """The generator *key* names; raises :class:`KeyError` for anything else."""
    return GENERATOR_BY_KEY[key]


@dataclass(frozen=True)
class SampleOptions:
    """What a sampling run does, as a dialog collected it."""

    generator: str = GENERATORS[0].key
    #: molecules asked of each seed structure; REINVENT dedupes after, so fewer may arrive
    per_input: int = 100
    unique: bool = True
    randomize: bool = True
    strategy: str = "multinomial"  # multinomial | beamsearch
    temperature: float = 1.0
    device: str = "auto"  # auto | cuda | cpu
    #: drop a generated molecule identical to the seed it came from (beamsearch always
    #: returns one, phase 0 §4a)
    drop_input: bool = True
    #: a fine-tuned model to sample from instead of the generator's stock prior (phase 4),
    #: as a path on *this* machine; ``""`` samples from the prior
    model: str = ""

    def to_json(self) -> dict:
        return {
            "generator": self.generator,
            "per_input": int(self.per_input),
            "unique": bool(self.unique),
            "randomize": bool(self.randomize),
            "strategy": self.strategy,
            "temperature": float(self.temperature),
            "device": self.device,
            "drop_input": bool(self.drop_input),
            "model": self.model,
        }

    @classmethod
    def from_json(cls, raw: object) -> SampleOptions:
        """*raw* as options, falling back to the defaults field by field."""
        blank = cls()
        if not isinstance(raw, dict):
            return blank
        known = {item.key for item in GENERATORS}
        generator = raw.get("generator")
        strategy = raw.get("strategy")
        device = raw.get("device")
        return replace(
            blank,
            generator=generator if generator in known else blank.generator,
            per_input=an_int(raw.get("per_input"), blank.per_input),
            unique=a_bool(raw.get("unique"), blank.unique),
            randomize=a_bool(raw.get("randomize"), blank.randomize),
            strategy=strategy if strategy in ("multinomial", "beamsearch") else blank.strategy,
            temperature=a_float(raw.get("temperature"), blank.temperature),
            device=device if device in ("auto", "cuda", "cpu") else blank.device,
            drop_input=a_bool(raw.get("drop_input"), blank.drop_input),
            model=a_str(raw.get("model"), blank.model),
        )


@dataclass(frozen=True)
class RunPaths:
    """A run's files, as the interpreter running REINVENT must name them.

    Every path is already translated for that interpreter (``/mnt/c/…`` for WSL), so nothing
    downstream has to know which side of the boundary it is on.
    """

    prior: str
    output: str
    seeds: str = ""


def an_int(value: object, fallback: int) -> int:
    return value if isinstance(value, int) and not isinstance(value, bool) else fallback


def a_float(value: object, fallback: float) -> float:
    if isinstance(value, bool):
        return fallback
    return float(value) if isinstance(value, (int, float)) else fallback


def a_bool(value: object, fallback: bool) -> bool:
    return value if isinstance(value, bool) else fallback


def a_str(value: object, fallback: str) -> str:
    return value if isinstance(value, str) else fallback


def wsl_launcher(settings: Settings, text: str = "") -> str:
    """The wsl.exe set in Settings (*text* wins while a dialog is open), else ``wsl.exe``
    found on PATH."""
    return (text or "").strip() or settings.tool_paths.get(WSL_EXE_TOOL, "").strip() or "wsl.exe"


def native_python(settings: Settings, text: str = "") -> str:
    """The configured native interpreter (*text* wins while a dialog is open), or ``""``."""
    raw = (text or "").strip() or settings.tool_paths.get(PYTHON_TOOL, "").strip()
    if not raw:
        return ""
    path = Path(raw).expanduser()
    if path.is_file():
        return str(path)
    return shutil.which(raw) or ""


def wsl_python(settings: Settings, text: str = "") -> str:
    """The configured WSL interpreter (a Linux path, not checked here), or ``""``; never off
    Windows."""
    if sys.platform != "win32":
        return ""
    return linux_path((text or "").strip() or settings.tool_paths.get(WSL_TOOL, "").strip())


def interpreter(
    settings: Settings, native_text: str = "", wsl_text: str = ""
) -> Interpreter | None:
    """The interpreter to run REINVENT in: the native one if set, else the WSL one."""
    native = native_python(settings, native_text)
    if native:
        return Interpreter(native)
    wsl = wsl_python(settings, wsl_text)
    return Interpreter(wsl, wsl=True, launcher=wsl_launcher(settings)) if wsl else None


def ready_problem(settings: Settings, native_text: str = "", wsl_text: str = "") -> str:
    """Why REINVENT cannot run, or ``""`` when it can be tried. Starts no process."""
    found = interpreter(settings, native_text, wsl_text)
    if found is None:
        return "REINVENT is not set up: set its Python under Edit ▸ Settings ▸ External"
    if not found.wsl and is_app_python(found.python):
        return "That interpreter is the one running chemsuite: REINVENT needs its own environment"
    return ""


def seed_problem(generator: Generator, seeds: list[str]) -> str:
    """Why *seeds* cannot be sampled from by *generator*, or ``""``.

    De novo takes no seeds. LibInvent needs at least one attachment point on a scaffold, and
    LinkInvent two warheads separated by a pipe; both are REINVENT's own markup, and a seed
    without it is rejected after the run starts rather than before, so it is checked here.

    One attachment point is enough, and three are fine: measured against REINVENT 4.9.34 in
    ``docs/generate/phase0.md`` §4d, which also found that the model discards the points' map
    numbers, so ``[*]``, ``[*:0]`` and ``[*:1]`` are one and the same seed.
    """
    if generator.seeds == 0:
        return ""
    if not seeds:
        return "There are no structures to generate from."
    if generator.key == "rgroups":
        bad = [text for text in seeds if text.count(ATTACHMENT) < 1]
        if bad:
            return (
                f"{_count(len(bad), len(seeds))} no attachment point. Mark where the "
                f"R-groups go with a {ATTACHMENT} atom."
            )
    if generator.key == "linker":
        bad = [text for text in seeds if WARHEAD_SEPARATOR not in text]
        if bad:
            return (
                f"{_count(len(bad), len(seeds))} not two warheads. Separate the two parts to "
                f"link with {WARHEAD_SEPARATOR}, each marked with {ATTACHMENT}."
            )
    return ""


def _count(bad: int, total: int) -> str:
    if bad == total:
        return "The structure has" if total == 1 else f"All {total:,} structures have"
    return f"{bad:,} of {total:,} structures have"


def wsl_file(path: Path | str, wsl: bool) -> str:
    """*path* as the interpreter sees it: ``C:\\x\\y`` becomes ``/mnt/c/x/y`` for a WSL run.

    For a native run the path is handed over as it is, so this is where a Windows path stops
    being one.
    """
    return windows_to_wsl(path) if wsl else str(path)


def model_in(model: str, generator: Generator, priors: Path) -> Path:
    """The model a run reads: a fine-tuned one when it was chosen, else *generator*'s prior."""
    return Path(model) if model.strip() else priors / generator.prior


def run_paths(options: SampleOptions, folder: Path, priors: Path, wsl: bool) -> RunPaths:
    """Where a run's prior, seeds and output are, named for the interpreter that will run it."""
    generator = generator_for(options.generator)
    seeds = folder / "seeds.smi" if generator.seeds else None
    return RunPaths(
        prior=wsl_file(model_in(options.model, generator, priors), wsl),
        output=wsl_file(folder / "sampled.csv", wsl),
        seeds="" if seeds is None else wsl_file(seeds, wsl),
    )


def render_toml(options: SampleOptions, paths: RunPaths) -> str:
    """The sampling config for *options*, as REINVENT's TOML.

    Only keys a run was seen to accept are written: the schema rejects anything it does not know
    (phase 0 §3a), and ``randomize_smiles`` is left out for a model not trained with it, which
    would otherwise warn and override us (§4a).
    """
    # The device is passed on the command line (``-d``), which is the form phase 0 exercised;
    # it is deliberately not repeated here, where only "cuda:0" was ever seen accepted.
    generator = generator_for(options.generator)
    lines = ['run_type = "sampling"']
    lines.extend(["", "[parameters]", f"model_file = {toml_string(paths.prior)}"])
    if generator.seeds:
        lines.append(f"smiles_file = {toml_string(paths.seeds)}")
    lines.append(f"output_file = {toml_string(paths.output)}")
    lines.append(f"num_smiles = {max(1, int(options.per_input))}")
    lines.append(f"unique_molecules = {toml_bool(options.unique)}")
    if generator.randomizes:
        lines.append(f"randomize_smiles = {toml_bool(options.randomize)}")
    if generator.strategies:
        lines.append(f'sample_strategy = "{options.strategy}"')
        if options.strategy == "multinomial":
            lines.append(f"temperature = {float(options.temperature)}")
    return "\n".join(lines) + "\n"


def toml_string(value: str) -> str:
    """*value* as a TOML basic string: the escapes are JSON's, so a Windows path is safe."""
    return json.dumps(str(value))


def toml_bool(value: bool) -> str:
    return "true" if value else "false"


def render_seeds(seeds: list[str]) -> str:
    """The seed file: one structure per line, as REINVENT reads it."""
    return "".join(f"{text}\n" for text in seeds)


def inception_problem(molecules: list[str]) -> str:
    """Why *molecules* cannot fill the inception memory, or ``""``.

    REINVENT reads the memory's molecules through the **prior's own vocabulary**, so a structure
    the prior was never trained to spell kills the run — and it does so inside start-up, before
    the first step, with ``RuntimeError: unknown token``
    (``models/reinvent/models/vocabulary.py``). The case that actually happens is a chemist
    pointing inception at the table a LibInvent or LinkInvent run filled: those structures carry
    REINVENT's own markup, the attachment point and the warhead separator, which no prior's
    vocabulary holds. Measured in ``docs/generate/phase6.md`` §3.
    """
    if not molecules:
        return "There are no structures to fill the inception memory with."
    marked = [
        text for text in molecules if ATTACHMENT in text or WARHEAD_SEPARATOR in text or "*" in text
    ]
    if marked:
        return (
            f"{_count(len(marked), len(molecules))} REINVENT's own markup in them "
            f"({ATTACHMENT} or {WARHEAD_SEPARATOR}). Inception takes whole molecules."
        )
    return ""
