"""UPB-P78352-Q9Y698. PSD-95 anchors stargazin-bound AMPA receptors.

PMID 12359873 (Schnell et al. 2002, PNAS 99:13902-7; hippocampal
slice cultures, biolistic transfection): the first two PDZ domains
of PSD-95 (DLG4) bind stargazin (CACNG2) directly and this anchors
AMPA receptors at synapses. More synaptic PSD-95 brought more AMPA
receptors to synapses with surface totals unchanged. More stargazin
raised extrasynaptic receptors but left synaptic currents unchanged
at fixed PSD-95. Compensatory mutations in the two proteins confirmed
the direct contact. The queue record PMID 20805473 compares TARPs
with cornichons and does not address PSD-95. No affinity or dwell
time is taken from either paper.

Surface stargazin joins a local edited receptor (l12_kif5c local),
and free DLG4 (the l12_scribble pool used by l08_dlg4) then holds the
decorated receptor. Held receptors cannot escape the patch or be
recycled by l12_dnm3 until both contacts end, so DLG4 supply, shared
with NR2B retention and the gamma-8 route of l11_cacng8, sets how
many stay. Stargazin beyond the available DLG4 leaves receptors
decorated but not held, the reported result. Sodium entry through
both new states uses the existing local conductance, so the summed
current at equal local receptor total is unchanged and only dwell
differs. Stargazin gating effects are left out.

Assumed: one stargazin equivalent per receptor (reported TARP numbers
per receptor vary from one to four), one DLG4 per held unit, release
of DLG4 before stargazin, and a decorated receptor that must shed
stargazin before leaving the patch, as l11_cacng8 does for gamma-8.
Surface stargazin starts at zero and is supplied for the comparison.
Count decorated and held once in the receptor and stargazin balances
and held once in DLG4.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_dlg4 import dlg4
from runs.contributions.l08_gria2 import LocalGlua2, local, outside, sodium_in, sodium_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StargazinDecoration(SkaPairing):
    source = (
        "PMID 12359873 context. Rates assumed: 1/(U T) encounter at "
        "unit partners and 2 T dwell, the gamma-8 values of l11_cacng8."
    )


class StargazinAnchor(SkaPairing):
    source = (
        "PMID 12359873, direct PDZ contact that sets synaptic receptor "
        "number. Rates assumed: 1/(U T) capture and the 4 T residence "
        "l11_cacng8 uses for the gamma-8 contact with the same scaffold."
    )


free, decorated, retained = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_cacng2", "local_glua2_cacng2", "dlg4_glua2_cacng2",
))
parts: tuple[Component, ...] = (
    StargazinDecoration(first=local, second=free,
                        pair=decorated).named("l01b_cacng2_dlg4_decoration"),
    StargazinAnchor(first=decorated, second=dlg4, pair=retained,
                    off=0.25 / T).named("l01b_cacng2_dlg4_anchor"),
    # Stargazin release and DLG4 capture both draw on the decorated receptor.
    Access(pool=decorated).named("l01b_cacng2_glua2_access"),
    *(LocalGlua2(receptors=s, ligand=outside, bath=sodium_out, cyt=sodium_in).named(name)
      for s, name in ((decorated, "l01b_cacng2_entry"), (retained, "l01b_cacng2_dlg4_entry"))),
)
# Compare held receptors, patch escape and DLG4-retained NR2B across
# stargazin at fixed DLG4, then across DLG4 at fixed stargazin.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
