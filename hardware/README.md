# IBM hardware jobs

Both scripts default to a dry run on a noisy snapshot of ibm_fez (no account needed).

```
cd hardware
python qae_job.py                      # dry run
python sqd_job.py --shots 2000         # dry run, about 2 minutes

python qae_job.py --backend ibm_fez    # submit; prints a job id
python qae_job.py --backend ibm_fez --retrieve <job_id>
python sqd_job.py --backend ibm_fez
python sqd_job.py --backend ibm_fez --retrieve <job_id>
```

Credentials: save your IBM Quantum account once on your own machine
(`QiskitRuntimeService.save_account(...)`) or set `QISKIT_IBM_TOKEN` and
`QISKIT_IBM_INSTANCE`. The scripts never ask for, store or print a token.

On real devices the sampler turns on dynamical decoupling (XpXm) and gate and
measurement twirling. Results land in `results/hardware/`.

Estimated QPU use at 4,000 shots: 5 short circuits for job 1 and 1 circuit for
job 2, well under a minute of quantum time each.

What each job can and cannot show
- `qae_job.py`: a noise study of Grover amplification on 4 qubits. Lookup-table oracle, so no speedup claim.
- `sqd_job.py`: plumbing for Part 1. On 16 qubits a random-bitstring control matches the device, so it cannot show a quantum signal. Needs 32+ qubits for that.

## Results on real hardware (ibm_kingston, 1 December 2026)

Both jobs ran on ibm_kingston (156-qubit Heron) with 4,000 shots, dynamical decoupling
and twirling on. They used 11 seconds of QPU time (8 s and 3 s).
Job ids: QAE `dc7mtedpv6mc73bso24g`, SQD `dc7mtgvm9nnc73d7ks70`.

QAE Grover-power scan (`results/hardware/qae_ibm_kingston.json`), true amplitude 0.125:

| Grover power k | Two-qubit gates | Ideal | Measured |
|---|---|---|---|
| 0 | 13 | 0.125 | 0.133 |
| 1 | 55 | 0.781 | 0.697 |
| 2 | 97 | 0.945 | 0.793 |
| 3 | 139 | 0.330 | 0.418 |
| 4 | 183 | 0.012 | 0.265 |

- The k = 0 circuit alone gives 0.133 (6% off). Using k up to 1 gives 0.107 (14% off), and using all k gives 0.142 (14% off).
- Amplification did not improve the estimate on this device. By k = 4 the signal is mostly gone.
- The device closely matches the ibm_fez noise-model prediction made beforehand.

SQD on N2 / CAS(10e,8o), 16 qubits (`results/hardware/sqd_ibm_kingston.json`):
- 33% of samples had the correct electron count.
- The recovered subspace has dimension 3,080 out of a full space of 3,136, so the diagonalisation is effectively exact (error 0.001 mHa).
- The random-bitstring control is also exact.
- As expected, this is a working pipeline, not evidence of a quantum advantage. That needs active spaces beyond exact diagonalisation.

## 32-qubit SQD on ibm_kingston (1 December 2026)

`sqd32_job.py`: N2 at 1.2 A, cc-pVDZ, CAS(10e,16o), 32 qubits, 19,079,424 determinants.
LUCJ circuit with heavy-hex-friendly pair interactions: 813 two-qubit gates, depth 505,
20,000 shots, 8 s of QPU time (job `dc7nu3tpv6mc73bsq3vg`). Exact CASCI: 70 s on a laptop.

| Samples per batch | Device samples | Noiseless circuit samples | Random bitstrings |
|---|---|---|---|
| 300 (subspace about 1.3% of the space) | 16.2 mHa | 167 mHa (270 configurations) | 35.9 mHa |
| 1,000 (subspace 6 to 8%) | 5.6 mHa | 167 mHa | 6.5 mHa |

For reference: Hartree-Fock error 245 mHa, CCSD error 10.6 mHa. Only 4.6% of device shots had
the right electron count; configuration recovery repairs the rest.

Reading: at equal subspace size the device samples beat random ones by about 2x, and with more
samples SQD beats CCSD. But the noiseless circuit state is 99.5% Hartree-Fock (33 distinct
bitstrings in 20,000 samples), so the device's advantage over random comes from noise spreading
samples around the reference state, not from the circuit's quantum state. This is a stronger test
of the workflow than the 16-qubit run, and still not a quantum advantage.
