"""Q96D03 DDIT4L (REDD2, RTP801L). Takes 14-3-3 off Akt-marked TSC so the GAP can return.

PMID 15632201 (Corradetti et al. 2005, J Biol Chem): RTP801 and
RTP801L both inhibit signaling through mTOR, acting downstream of AKT
and upstream of TSC2. That is the only direct statement about DDIT4L.
The molecular step is borrowed from its paralog. PMID 18198340
(DeYoung et al. 2008, Genes Dev): growth factor signaling puts TSC2
into an inhibitory association with 14-3-3, REDD1 binds 14-3-3, and
hypoxia and REDD1 release TSC2 from it. PMID 15545625 (Brugarolas et
al. 2004, Genes Dev): REDD1 lowers S6K phosphorylation only with
TSC1 and TSC2 present. Whether REDD1 contacts 14-3-3 directly was
later questioned on structural grounds (recalled, not re-read), and
nothing of the kind is measured for DDIT4L. The shuttle below is an
assumed mechanism by homology.

Two steps on stocks that exist. First, one 14-3-3 unit (shared YWHAB,
l04_brf1_ywhab) holds the AKT-displaced phospho-TSC complex of
l05_4ebp1, which keeps it from the Rag-dependent lysosomal return and
PP2A reset of l06_tsc_return. This step is new and acts without
DDIT4L whenever AKT1 has displaced TSC. Set its binding to zero to
recover the earlier behavior. Second, DDIT4L takes the 14-3-3 unit off
the held complex, releasing phospho-TSC to return, and later lets the
14-3-3 unit go.

Second signaling step: released TSC regains GAP activity toward RHEB
(l09_rheb) after reset, so RHEB-GTP and mTORC1 entry fall as DDIT4L
rises. The route sits downstream of AKT1 and upstream of TSC, as the
source places it. 14-3-3 on DDIT4L is unavailable to the other
clients of that pool for its stay.

Off without DDIT4L, which starts at zero. Compare RHEB-GTP, 4E-BP1
release and active TSC at matched AKT1 across DDIT4L. The held complex
counts one TSC complex with its effective phosphate and one 14-3-3.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_brf1_ywhab import ywhab
from runs.contributions.l05_4ebp1 import displaced
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReddShuttle(Component):
    source = (
        "PMID 18198340 for 14-3-3 on growth factor-marked TSC2 and its "
        "release by REDD1, applied to DDIT4L by homology with PMID "
        "15632201. No rate is measured. Assumed: 1/(U T) binding and 2 T "
        "residence of 14-3-3 on phospho-TSC, as for the other YWHAB "
        "clients, 1/(U T) transfer of the 14-3-3 unit to DDIT4L, and a "
        "2 T stay there. One 14-3-3 unit per TSC complex. No phosphate "
        "is added or removed here."
    )
    adaptor: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    redd: Stock = reads_amount(U)
    taken: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    parting = parameter(0.5 / T, nonnegative=True)
    retain = cycle(rate=binding * adaptor * soluble,
                   per_cycle=[spend(1, adaptor), spend(1, soluble), form(1, held)], publish_extent=True)
    restore = cycle(rate=release * held,
                    per_cycle=[spend(1, held), form(1, soluble), form(1, adaptor)])
    shuttle = cycle(rate=transfer * redd * held,
                    per_cycle=[spend(1, redd), spend(1, held), form(1, taken), form(1, soluble)],
                    publish_extent=True)
    part = cycle(rate=parting * taken,
                 per_cycle=[spend(1, taken), form(1, redd), form(1, adaptor)])


redd, held, taken = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_ddit4l", "ywhab_phospho_tsc_off_lysosome", "ywhab_ddit4l",
))
parts: tuple[Component, ...] = (
    ReddShuttle(adaptor=ywhab, soluble=displaced, held=held, redd=redd,
                taken=taken).named("l06_ddit4l_ywhab_tsc_shuttle"),
    Access(pool=redd).named("l06_available_ddit4l_access"),
    synthesis(redd, 0 * U / T, source="Optional stress-induced DDIT4L supply. No Translation makes it."),
    degradation(redd, 0.5 / T,
                source="Assumed short 2 T free lifetime for a stress-induced regulator. Not measured for DDIT4L."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
