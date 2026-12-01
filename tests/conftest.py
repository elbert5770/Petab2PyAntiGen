import os
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
# PEtab benchmark collection; override with PETAB_BENCHMARK_DIR
BENCHMARK = Path(os.environ.get("PETAB_BENCHMARK_DIR", ROOT.parent / "petab-benchmark-problems"))


@pytest.fixture(scope="session")
def zheng_petab():
    d = BENCHMARK / "problems" / "Zheng_PNAS2012" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Zheng_PNAS2012 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def zhao_petab():
    d = BENCHMARK / "problems" / "Zhao_QuantBiol2020" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Zhao_QuantBiol2020 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def weber_petab():
    d = BENCHMARK / "problems" / "Weber_BMC2015" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Weber_BMC2015 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def sneyd_petab():
    d = BENCHMARK / "problems" / "Sneyd_PNAS2002" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Sneyd_PNAS2002 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def smith_petab():
    d = BENCHMARK / "problems" / "Smith_BMCSystBiol2013" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Smith_BMCSystBiol2013 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def schwen_petab():
    d = BENCHMARK / "problems" / "Schwen_PONE2014" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Schwen_PONE2014 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def salazar_petab():
    d = BENCHMARK / "problems" / "SalazarCavazos_MBoC2020" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab SalazarCavazos_MBoC2020 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def lang_petab():
    d = BENCHMARK / "problems" / "Lang_PLOSComputBiol2024" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Lang_PLOSComputBiol2024 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def elowitz_petab():
    d = BENCHMARK / "problems" / "Elowitz_Nature2000" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Elowitz_Nature2000 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def fiedler_petab():
    d = BENCHMARK / "problems" / "Fiedler_BMCSystBiol2016" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Fiedler_BMCSystBiol2016 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def fujita_petab():
    d = BENCHMARK / "problems" / "Fujita_SciSignal2010" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Fujita_SciSignal2010 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def giordano_petab():
    d = BENCHMARK / "problems" / "Giordano_Nature2020" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Giordano_Nature2020 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def isensee_petab():
    d = BENCHMARK / "problems" / "Isensee_JCB2018" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Isensee_JCB2018 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def laske_petab():
    d = BENCHMARK / "problems" / "Laske_PLOSComputBiol2019" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Laske_PLOSComputBiol2019 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def liu_petab():
    d = BENCHMARK / "problems" / "Liu_IFACPapersOnLine2025" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Liu_IFACPapersOnLine2025 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def lucarelli_petab():
    d = BENCHMARK / "problems" / "Lucarelli_CellSystems2018" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Lucarelli_CellSystems2018 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def okuonghae_petab():
    d = BENCHMARK / "problems" / "Okuonghae_ChaosSolitonsFractals2020" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Okuonghae_ChaosSolitonsFractals2020 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def oliveira_petab():
    d = BENCHMARK / "problems" / "Oliveira_NatCommun2021" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Oliveira_NatCommun2021 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def perelson_petab():
    d = BENCHMARK / "problems" / "Perelson_Science1996" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Perelson_Science1996 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def rahman_petab():
    d = BENCHMARK / "problems" / "Rahman_MBS2016" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Rahman_MBS2016 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def raia_petab():
    d = BENCHMARK / "problems" / "Raia_CancerResearch2011" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Raia_CancerResearch2011 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def raimundez_petab():
    d = BENCHMARK / "problems" / "Raimundez_PCB2020" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Raimundez_PCB2020 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture
def project_modules():
    """``project_modules(path)``: put a problem folder on ``sys.path`` as the only one, with its own ``AntiGen_paths`` and ``Modules`` package.
    Every problem has packages of those names, and ``sys.modules`` would otherwise keep the first problem imported by any test."""
    import sys

    def use(project):
        for name in [n for n in sys.modules if n == "AntiGen_paths" or n == "Modules" or n.startswith("Modules.")]:
            del sys.modules[name]
        sys.path[:] = [p for p in sys.path if Path(p).parent.name != "problems"]          # the other problems' folders
        sys.path.insert(0, str(project))

    return use


@pytest.fixture(scope="session")
def crauste_petab():
    d = BENCHMARK / "problems" / "Crauste_CellSystems2017" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Crauste_CellSystems2017 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def chen_petab():
    d = BENCHMARK / "problems" / "Chen_MSB2009" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Chen_MSB2009 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def bruno_petab():
    d = BENCHMARK / "problems" / "Bruno_JExpBot2016" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Bruno_JExpBot2016 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def brannmark_petab():
    d = BENCHMARK / "problems" / "Brannmark_JBC2010" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Brannmark_JBC2010 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def borghans_petab():
    d = BENCHMARK / "problems" / "Borghans_BiophysChem1997" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Borghans_BiophysChem1997 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def boehm_petab():
    d = BENCHMARK / "problems" / "Boehm_JProteomeRes2014" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Boehm_JProteomeRes2014 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def blasi_petab():
    d = BENCHMARK / "problems" / "Blasi_CellSystems2016" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Blasi_CellSystems2016 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def bertozzi_petab():
    d = BENCHMARK / "problems" / "Bertozzi_PNAS2020" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Bertozzi_PNAS2020 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def beer_petab():
    d = BENCHMARK / "problems" / "Beer_MolBioSystems2014" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Beer_MolBioSystems2014 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def bachmann_petab():
    d = BENCHMARK / "problems" / "Bachmann_MSB2011" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Bachmann_MSB2011 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def armistead_petab():
    d = BENCHMARK / "problems" / "Armistead_CellDeathDis2024" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Armistead_CellDeathDis2024 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d


@pytest.fixture(scope="session")
def alkan_petab():
    d = BENCHMARK / "problems" / "Alkan_SciSignal2018" / "v1"
    if not (d / "problem.yaml").exists():
        pytest.skip(f"PEtab Alkan_SciSignal2018 not found at {d} (set PETAB_BENCHMARK_DIR)")
    return d
