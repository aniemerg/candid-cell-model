"""Q8WWG1 NRG4. A low-affinity neuregulin that engages ERBB4 only.

Harari et al. 1999 (Oncogene 18:2681; cells expressing defined ERBB
receptors): the EGF-like domain of neuregulin-4 binds ERBB4 with low
affinity and stimulates its tyrosine phosphorylation, with no direct
binding to EGFR, ERBB2 or ERBB3. GO:0048018 IDA (PMID 23033483)
records the ligand activity.

The cell had NRG1 and NRG2 on ERBB3 and ERBB4 and NRG3 on ERBB4. Add
NRG4 as a soluble ectodomain pool that takes one surface ERBB4 chain
(the l12_nrg3 pool, shared with NRG1, NRG2-beta, NRG3 and the WWP1
and ITCH docking of unliganded receptor) and marks it with one ATP.

Recruited partner: ERBB4, with its dimer partner implicit as in
l12_nrg3. Second step affected, twice. ERBB4 on NRG4 is absent from
the other neuregulins, and unlike NRG1 or NRG2 an NRG4 pulse spends
no ERBB3, HER2 or PI3K. The marked receptor is given the fate that
l07_erbb4_s80_esr1 gives NRG1- and NRG3-marked receptor: surface
ADAM17 sheds it to the m80 stub, from which gamma-secretase releases
s80 for the ESR1 dimer. That it is cleaved like the others is
assumed; isoform selectivity (JM-a) is not resolved.

Low affinity is represented by a fourfold shorter dwell than NRG3, an
assumed factor, not a converted dissociation constant. Shedding of
the membrane-bound precursor is not resolved; the pulse is supplied
as free ligand. No ligand by default. Compare NRG3-bound ERBB4, s80
and ERBB3-PI3K docking for equal NRG4 and NRG1 pulses. Illustrative,
untested.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_erbb4_s80_esr1 import EctodomainShedding, shed, stub
from runs.contributions.l07_nrg1 import enzyme as adam17
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_nrg3 import NeuregulinContact, receptor as erbb4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LowAffinityContact(NeuregulinContact):
    source = (
        "Q8WWG1, Oncogene 18:2681. No constant is transcribed. "
        "Borrowed from l12_nrg3: 1/(U T) encounter and the 0.25/(U T) "
        "single tail mark at unit ATP. Assumed: 0.5 T dwell, a quarter "
        "of the NRG3 dwell, to stand for the low affinity. With unit "
        "ATP about one contact in nine is marked before release."
    )


class MarkedReceptorShedding(EctodomainShedding):
    source = (
        "R-HSA-1251992 as used in l07_erbb4_s80_esr1. Borrow its "
        "1/(U T) at unit surface ADAM17, enzyme retained, water "
        "buffered. The shed ectodomain carries its ligand."
    )


ligand, engaged, marked = states = tuple(
    cell.stock(cytosol, name, U) for name in ("outside_nrg4", "nrg4_erbb4", "nrg4_phospho_erbb4")
)
parts: tuple[Component, ...] = (
    LowAffinityContact(ligand=ligand, receptor=erbb4, engaged=engaged, marked=marked,
                       donor=atp_c, released=adp_c,
                       dissociation=2 / T).named("l05b_nrg4_erbb4_contact"),
    MarkedReceptorShedding(protease=adam17, marked=marked, stub=stub,
                           shed=shed).named("l05b_erbb4_shedding_nrg4"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
