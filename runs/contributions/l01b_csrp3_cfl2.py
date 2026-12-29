"""UPB-P50461-Q9Y281. Muscle LIM protein raises CFL2 filament loss.

PMID 19752190 (Papalouka et al. 2009, Mol Cell Biol; human cardiac
and skeletal muscle, binding assays and in vitro depolymerization):
MLP (CSRP3) binds CFL2 directly through its inter-LIM region and the
CFL2 amino-terminal region, and enhances CFL2-dependent F-actin
depolymerization, with the largest effect at an MLP to CFL2 molar
ratio of 2:1. The complex forms more strongly at pH 6.8 and with
phosphorylated CFL2. Calcium has no effect. The abstract gives no
fold change or rate. PMID 12507422 and 15205937 give other CSRP3
partners (telethonin, N-RAP and alpha-actinin).

The state that matters is CFL2 paired with MLP. Mobile CSRP3
(l01_csrp3) binds free unphosphorylated CFL2 (l12_cfl2) reversibly,
and the pair removes ADP-actin from undecorated mature ACTC1 polymer
into the same released pool as free CFL2 does (l12_cfl2), at a higher
rate per CFL2. The substrate that responds is that polymer, and with
it thin-unit assembly, twinfilin capture and ATP recharge of released
actin. Paired CFL2 is not a LIMK1 substrate here, and paired CSRP3 is
unavailable to telethonin docking or N-RAP.

Assumed: a 1:1 pair, so the measured optimum at 2:1 and any fall
beyond it are not reproduced. A twofold gain per paired CFL2, chosen
as the smallest clear enhancement, since the size was not available.
Permissive pH. Binding of MLP to pSer3 CFL2, which the paper reports
as stronger, is left out because its effect on SSH1 recovery is not
established. Hepatocyte CFL2 totals near 248000 copies per cell (PMID
35579278) and half-lives of 162.639 and 165.683 h (PMID 29449567) are
not muscle values and set nothing here. Count the pair once toward
CSRP3 and once toward CFL2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_actc1 import mature
from runs.contributions.l01_csrp3 import free as mobile_csrp3
from runs.contributions.l12_cfl2 import free as free_cfl2, released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LimCofilinPair(Component):
    source = (
        "PMID 19752190. Rates assumed: 1/(U T) encounter at unit "
        "partners and 2 T residence as for other CSRP3 contacts in "
        "l01_csrp3. Filament loss at 0.2/(U T), twice the 0.1/(U T) "
        "that l12_cfl2 uses for free CFL2. The pair is retained and "
        "one ADP-actin leaves the polymer per event."
    )
    lim: Stock = reads_amount(U)
    cofilin: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    loss = parameter(0.2 / (U * T), nonnegative=True)
    bind = cycle(rate=association * lim * cofilin,
                 per_cycle=[spend(1, lim), spend(1, cofilin), form(1, pair)])
    unbind = cycle(rate=dissociation * pair,
                   per_cycle=[spend(1, pair), form(1, lim), form(1, cofilin)])
    disassemble = flow(source=polymer, target=released, rate=loss * pair * polymer,
                       publish_total=True)


pair = cell.stock(cytosol, "csrp3_cfl2", U)
parts: tuple[Component, ...] = (
    LimCofilinPair(lim=mobile_csrp3, cofilin=free_cfl2, pair=pair, polymer=mature,
                   released=released).named("l01b_csrp3_cfl2_pair"),
)
# Compare released ADP-actin and thin units across CSRP3 pulses at fixed
# CFL2 and LIMK1. Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {pair: 0 * U}
