"""P61981 14-3-3 gamma and Q8WYL5 SSH1L. At matched phosphorylated
SSH1L vary 14-3-3 gamma dimers and compare the SSH1L left for
calcineurin reset, free cofilin, and the gamma dimers left for
tyrosine hydroxylase, MARK3, MITF-M and the other gamma clients.

PMID 15159416 (Nagata-Ohashi 2004, J Cell Biol 165:465, cultured
cells): 14-3-3 proteins bind phosphorylated SSH1L and keep it in the
cytoplasm, away from the F-actin that activates it, and growth factor
stimulation releases it to lamellipodia. l12_ssh1_reset holds the
Ser978-marked form on 14-3-3 zeta. The entry adds gamma as a binder
of SSH1 (PMID 15159416 and the gamma interactome of PMID 15454081).
Demonstrated: 14-3-3 binding of phospho-SSH1L and its inhibitory
direction. Assumed: that gamma holds the same marked form as zeta
with the same rates, one dimer per SSH1L. The two isoforms then
split marked SSH1L by amount and not by an invented preference.

A held SSH1L is not a substrate for mobile calcineurin and does not
return to the active, filament-sensitive pool. Count one SSH1L, one
phosphate and one gamma dimer in the held state. Hepatocyte copies
in the entry (YWHAG 460000, SSH1 3720 per cell, PMID 35579278) say
gamma is in large excess there but do not set a free dimer U.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_mitf_ywha import AdapterBinding, gamma
from runs.contributions.l12_ssh1_reset import marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlingshotHold(AdapterBinding):
    source = (
        "PMID 15159416 gives direction only. Borrow the 14-3-3 zeta "
        "hold of l12_ssh1_reset: 1/(U T) association and 0.5/T "
        "dissociation."
    )


# Owned here: the gamma-held state. Marked SSH1L and gamma dimers keep
# their owners and their one policy each (ssh1l_ps978_access in
# l12_ssh1_reset, ywhag_access in l05_mitf_ywha). The held state has
# one route out and carries no policy.
held = cell.stock(cytosol, "ssh1l_ps978_ywhag", U)
parts: tuple[Component, ...] = (
    SlingshotHold(factor=marked, vacant=gamma, bound=held).named("l01_ssh1l_ywhag"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
