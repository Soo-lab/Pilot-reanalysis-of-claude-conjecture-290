# Locations to inspect yourself (GRCm39 / mm39)

IGV: set genome to **Mouse GRCm39 (mm39)**, load `data/cram/*.cram`,
and keep `data/ref/GRCm39.fa` in place (CRAM needs it).

What to look for: a real mutation shows the same non-reference base in many reads,
on both strands, away from read ends. An artefact clusters at read ends or on one strand only.


## Kras  (`6:145162263-145197202`)

_driver; conjecture says each group has a different Kras or Trp53 mutation_

- no variants survived filtering in this gene

## Trp53  (`11:69469669-69482701`)

_driver; same_

- `11:69479968-69480088` — G>T at 11:69480028
- `11:69480353-69480473` — G>T at 11:69480413

## Apc  (`18:34353942-34455605`)

_fourth tumor should carry nonsense mutations here_

- no variants survived filtering in this gene

## Ptpn11  (`5:121268596-121329496`)

_SHP2 G503V reported in group A_

- no variants survived filtering in this gene

## Rpa1  (`11:75188992-75239455`)

_the single marker shared across groups; conjecture calls it probably an RNA-editing artifact_

- `11:75205637-75205757` — G>A at 11:75205697
