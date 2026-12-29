"""UPB-Q5VU43-Q99996. Myomegalin and AKAP450 stabilize each other.

PMID 25217626 (Wang et al. 2014, J Cell Sci; cultured human cells,
immunoprecipitation and knockdown): the widely expressed myomegalin
isoform MMG8 sits at the cis-Golgi, binds AKAP450, and the two
proteins depend on that contact for stability. Lowering either one
lowers the other. PMID 27666745 places the pair in CAMSAP2 minus-end
attachment at the Golgi. No half-life of an unpaired form was measured.

The existing cell pairs them (l12_camsap2: docked GM130:AKAP450 plus
myomegalin gives the ready scaffold) but lets neither be lost when
unpaired. Add the two missing losses. Free myomegalin is retired
first-order. Docked AKAP450 that carries no myomegalin is retired
too, returning its GM130 site. The paired ready scaffold and the
states built on it are untouched, so pairing lengthens the lifetime
of both. What remains for existing consumers: less free myomegalin
for scaffold loading and EB3 or CAMSAP2 capture when AKAP450 is
scarce, and fewer docked scaffolds for gamma-TuRC recruitment
(l02_akap9) when myomegalin is scarce.

Assumed: a 6 h half-life for each unpaired form, mapped at the 10 min
per T that l02_akap9 uses. It is about one fifth of the hepatocyte
whole-protein AKAP9 half-lives of 30.422 and 32.267 h (PMID 29449567),
chosen only so that loss is visible within the 48 to 72 h of a
knockdown. Mobile AKAP450 keeps its single existing loss in l02_akap9
and gamma-TuRC-loaded AKAP450 is left alone. Retired AKAP450 leaves
the model as fragments. Both values are replaceable.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_akap9 import anchor, docked
from runs.contributions.l12_camsap2 import myomegalin
from runs.protein_turnover import degradation

# ln 2 over 6 h at 6 T per hour.
unpaired = 0.693147 / (6 * 6 * T)


class UnpairedScaffoldLoss(Component):
    source = (
        "PMID 25217626 direction only. Assumed 6 h half-life at 10 min "
        "per T for Golgi-docked AKAP450 without myomegalin. One GM130 "
        "site is returned for each scaffold retired."
    )
    docked: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    rate = parameter(unpaired, nonnegative=True)
    retire = cycle(rate=rate * docked,
                   per_cycle=[spend(1, docked), form(1, anchor)], publish_extent=True)


parts: tuple[Component, ...] = (
    degradation(myomegalin, unpaired,
                source="PMID 25217626 direction only. Assumed 6 h half-life of free myomegalin at 10 min per T."),
    UnpairedScaffoldLoss(docked=docked, anchor=anchor).named("l01b_pde4dip_akap9_unpaired_akap450_loss"),
)
# Compare ready scaffolds, Golgi-anchored CAMSAP2 ends and loaded gamma-TuRC
# across myomegalin and AKAP450 pulses supplied alone or together.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {}
