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
