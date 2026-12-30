"""Q9Y2Z0. SUGT1 brings HSP90 to a mitotic MIS12C client that SCF
would otherwise retire.

PMID 14761955 (Lee 2004, purified proteins, NMR): the SUGT1 CS domain
binds HSP90 without ATP. The TPR domain binds neither HSP90 nor HSP70.
PMID 20404110 (Davies 2010, human cells): HSP90-SGT1 interacts with
the MIS12 complex. Inhibiting HSP90 or SGT1 destabilizes it and delays
alignment. Co-inhibiting SGT1 and the SCF subunit SKP1 raises MIS12
complexes at kinetochores again. The abstract gives directions only.

Follow the client. Free SUGT1 loads an HSP90AA1 dimer shared with
FKBP8 and receptor folding. The loaded adaptor holds one unpaired
DSN1 chain out of reach of SCF and hands it to NSL1 with one ATP,
entering the existing DSN1:NSL1 head of l01_mis12. Unheld DSN1 either
pairs directly as before or is tagged by the cytosolic SCF core and
sent to the shared proteasome. Compare MIS12C, KNL1C capture, free
HSP90 dimer and proteasome slots at matched chains with and without
SUGT1, and with the SCF tagging coefficient at zero.

Assumed: DSN1 is the exposed subunit. The abstract names the complex
only, so the choice of chain is replaceable. The less robust
microtubule sites seen without both factors are not represented.
The pathogen-effector record in the packet (PMID 23935490) is out of
scope and unused. Everything stays at zero without the mitotic chain
pulse of l01_mis12 and a SUGT1 supply. No abundance was supplied for
SUGT1, so its zero default is a switch, not a measured absence.
Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_mis12 import dsn, nsl, second
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fbxo17 import core
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free as proteasome
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SgtAdaptor(Component):
    source = (
        "PMID 14761955: nucleotide-independent CS domain binding. Borrow "
        "the l12_fkbp8 per-site scale, 1/(U T) binding and 2 T residence. "
        "Assumed: one SUGT1 unit per HSP90AA1 dimer, with SUGT1 "
        "self-association and other cochaperones on the dimer permissive."
    )
    cochaperone: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=binding * cochaperone * dimer,
                 per_cycle=[move(1, dimer, adaptor), spend(1, cochaperone)])
    unload = cycle(rate=release * adaptor,
                   per_cycle=[move(1, adaptor, dimer), form(1, cochaperone)])


class DsnChaperoning(Component):
    source = (
        "PMID 20404110. Assumed: 1/(U T) client capture and 2 T "
        "unproductive residence, as for the adaptor. Handoff to NSL1 "
        "at 1/(U2 T) equals the unassisted join at 1 U ATP, so the "
        "benefit here is protection, not faster pairing. Borrow one "
        "ATP per productive HSP90 pass from l12_dnajc7. The adaptor "
        "is retained and returns loaded."
    )
    adaptor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    handoff = parameter(1 / (U * U * T), nonnegative=True)
    hold = cycle(rate=capture * adaptor * client,
                 per_cycle=[move(1, adaptor, held), spend(1, client)])
    slip = cycle(rate=escape * held,
                 per_cycle=[move(1, held, adaptor), form(1, client)])
    deliver = cycle(rate=handoff * held * partner * atp,
                    per_cycle=[move(1, held, adaptor), spend(1, partner), form(1, head),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


class DsnTagging(Component):
    source = (
        "PMID 20404110 supports SKP1-dependent turnover. The F-box "
        "receptor is not identified, so its abundance is absorbed in an "
        "effective 0.2/(U2 T) transfer read from the cytosolic SCF core, "
        "which is retained. Assumed slower than pairing so the unassisted "
        "yield stays near the earlier cohort. One precharged package per "
        "chain. Not fitted to the reported loss."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(0.2 / (U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * donor * client,
                per_cycle=[spend(1, donor), spend(1, client), form(1, tagged)],
                publish_extent=True)


sgt1, adaptor, held, tagged, busy, retired = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_sugt1", "sugt1_hsp90aa1_dimer", "sugt1_hsp90aa1_dsn1",
        "tagged_mitotic_dsn1", "proteasome_dsn1", "dsn1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    synthesis(sgt1, 0 * U / T, source="Optional SUGT1 supply. Abundance not supplied."),
    degradation(sgt1, 0.05 / T, source="Borrow the 20 T free HSPA8 lifetime. Free form only."),
    *(Access(pool=s).named("l02b_" + label) for s, label in (
        (sgt1, "free_sugt1_access"), (adaptor, "sugt1_hsp90_access"),
        (held, "sugt1_hsp90_dsn1_access"),
    )),
    SgtAdaptor(cochaperone=sgt1, dimer=empty, adaptor=adaptor).named("l02b_sugt1_hsp90_loading"),
    DsnChaperoning(adaptor=adaptor, client=dsn, held=held, partner=nsl, head=second,
                   atp=atp_c, adp=adp_c, pi=phosphate_c).named("l02b_sugt1_dsn1_chaperoning"),
    DsnTagging(ligase=core, donor=donor, client=dsn, tagged=tagged).named("l02b_scf_dsn1_tag"),
    Delivery(extracted=tagged, available=proteasome, occupied=busy).named("l02b_deliver_dsn1"),
    Process(bound=busy, free=proteasome, products=retired).named("l02b_process_dsn1"),
)
# Adaptor counts one SUGT1 and one HSP90AA1 dimer. Held adds one DSN1.
# Tagged, proteasome and peptide equivalents keep one DSN1 and one
# ubiquitin package. Occupied slots count in proteasome capacity.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_sugt1 = measured_lifetime("SUGT1", sgt1)
parts = life_sugt1.renew(parts)
start.update(life_sugt1.start)
