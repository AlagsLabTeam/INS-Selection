"""02. Measure VNTR length and haplotype on each read, and call two alleles per participant.

For each participant, the INS region of the GRCh38 PacBio alignment is copied locally,
every read spanning rs689, rs3842752, rs3842753 and the whole VNTR gives the three
variant alleles and the repeat length from the same molecule, and two alleles are
called (rules in ins_vntr_longread.call_alleles). The per-read lengths are saved too,
so 03 can redo the calls without fetching again.

Several thousand participants take several hours. Run from a Terminal so a notebook
disconnect does not stop it, for example:

    cd /home/jupyter && nohup /opt/conda/envs/jupyter/bin/python \
        <repo>/aou_longread_vntr/02_call_alleles.py > ins/lr_all.log 2>&1 &

The run writes as it goes and skips participants already done, so it can be restarted.
Writes ins/lr_all_alleles.tsv and ins/lr_all_alleles_reads.tsv (participant-level).
"""

import common

lr = common.setup()
people = common.read_people()
print("participants to run:", len(people), flush=True)
lr.run_people(people, common.ALLELES)
print("done", flush=True)
