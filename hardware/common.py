"""Shared helpers for the two IBM jobs.

Credentials: these scripts never ask for or print a token. Save your account once
on your own machine (QiskitRuntimeService.save_account) or set QISKIT_IBM_TOKEN /
QISKIT_IBM_INSTANCE in your shell; QiskitRuntimeService() picks them up.
"""
import json, pathlib, sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
OUT = ROOT / "results" / "hardware"
OUT.mkdir(parents=True, exist_ok=True)


def get_backend(name):
    """'fake_fez' / 'fake_sherbrooke' -> local noisy simulator built from a device snapshot.
    Anything else -> the real IBM backend of that name (needs a saved account)."""
    if name.startswith("fake_"):
        from qiskit_aer import AerSimulator
        import qiskit_ibm_runtime.fake_provider as fp
        cls = {"fake_fez": fp.FakeFez, "fake_sherbrooke": fp.FakeSherbrooke}[name]
        return AerSimulator.from_backend(cls()), True
    from qiskit_ibm_runtime import QiskitRuntimeService
    return QiskitRuntimeService().backend(name), False


def make_sampler(backend, is_fake, shots):
    from qiskit_ibm_runtime import SamplerV2
    sampler = SamplerV2(mode=backend)
    sampler.options.default_shots = shots
    if not is_fake:                                   # error suppression available on real devices
        sampler.options.dynamical_decoupling.enable = True
        sampler.options.dynamical_decoupling.sequence_type = "XpXm"
        sampler.options.twirling.enable_gates = True
        sampler.options.twirling.enable_measure = True
    return sampler


def save(name, payload):
    path = OUT / name
    path.write_text(json.dumps(payload, indent=2))
    return path
