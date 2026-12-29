"""Q99750 MDFI (I-mf) and P15173 myogenin. The step behind the reported
negative effect is sequestration: MDFI binds the myogenic bHLH factor
and keeps it from its DNA-binding partner. Here it takes free myogenin
before E47 pairing, so fewer myogenin:E47 dimers form in l07_myogenin.
What changes downstream is everything that dimer does: the CHRND
promoter and its acetylcholine receptor delta output in l01_myog_chrnd,
the MIR206 site of l07_myogenin, and the CSRP3 ternary complex that
reads the same dimer.

Record and reading. PMID 8797820 is the record for this signed edge and
was not read here; PMID 16713569 is a later report. The step written is
the documented I-mf behavior: it associates with myogenic bHLH proteins
and blocks their DNA binding, holding them out of productive
heterodimers. Borrowed, not measured: that behavior for myogenin.
Assumed: 1:1 binding, both rates, and that the bound factor is inert,
so inhibition is occupancy rather than a changed affinity for E47.

Written on the free factor rather than the dimer, which is the simpler
of the two readings the literature allows and the one that leaves the
existing pairing untouched: if MDFI proves to strip assembled dimers,
that term belongs beside this one. Not modeled: MDFI's reported
cytoplasmic retention of its partners, since this cell keeps myogenin
nuclear, and its action on the other myogenic factors, which have their
own pools. Both are unknowns and not zeros. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_myogenin import protein
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MyogenicBlock(InhibitorBinding):
    source = (
        "Record not read here; the direction is the documented I-mf "
        "block of myogenic bHLH DNA binding. Assumed 1/(U T) encounter "
        "and 2 T residence, the l12_tgfb1i1 inhibitor scale, against "
        "the 1/(U T) E47 pairing of l07_myogenin, so at unit inputs "
        "blocking and pairing are comparable."
    )


# Owned here: nuclear MDFI and the held factor. Free myogenin keeps its
# owner, l07_myogenin, and its one policy there (myogenin_access_0),
# under which this binding competes with E47 pairing and with the
# factor's own loss. MDFI carries its own policy. The held state has
# one route out, release.
mdfi = cell.stock(nucleus, "nuclear_mdfi", U)
held = cell.stock(nucleus, "mdfi_myogenin", U)
parts: tuple[Component, ...] = (
    MyogenicBlock(inhibitor=mdfi, partner=protein, bound=held).named("l01_mdfi_holds_myogenin"),
    RemodelerAccess(pool=mdfi).named("l01_nuclear_mdfi_access"),
    synthesis(mdfi, 0 * U / T, source=(
        "Optional MDFI pulse, off by default. No Translation makes it yet. "
        "The nuclear amount is unknown and not zero."
    )),
    degradation(mdfi, 0.1 / T, source=(
        "Borrow the 10 T free myogenin lifetime of l07_myogenin. The only "
        "loss of MDFI. A MDFI holding myogenin is protected."
    )),
)
start: dict[Stock, Quantity] = {mdfi: 0 * U, held: 0 * U}
