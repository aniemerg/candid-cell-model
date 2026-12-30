'Human Complex Portal CPX-2490, complex-9606.tsv line 2249. Actin-related protein 2/3 complex, ARPC1A-ACTR3B-ARPC5 variant. ARPC2 O15144 x1, ARPC3 O15145 x1, ARPC5 O15511 x1, ARPC4 P59998 x1, ACTR2 P61160 x1, ARPC1A Q92747 x1, ACTR3B Q9P1U1 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 26655834, 32661131.'

# The ARPC1A+ARPC5 accounting set can enter either its original ACTR3 assembly or an ACTR3B
# heptamer. Five other chains are grouped for bookkeeping. No free five-chain intermediate is
# established.
# Assume a single ATP to ADP and phosphate commitment per complex, analogous to the ACTR3
# priming proxy. After that step, pool all ACTR3B variants for filament capture, ACTB addition
# and MICAL2-dependent release. PMID 34106209, cells and purified proteins, supports distinct
# ACTR3B turnover. Paralogy supports proposed subunit combinations without resolving their
# individual rates.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for ARPC2, ARPC4,
# ACTR2, ARPC3, ACTR3B. Bound copies are protected from free-chain turnover.
# Coupling the ATP cost to an explicit phosphate product closes the hydrolysis proxy. Neither
# cost nor timing is measured here.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l12_arpc5l
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_mical2_coro1c import free3b as destination
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-2490, complex-9606.tsv line 2249. Actin-related protein 2/3 complex, ARPC1A-ACTR3B-ARPC5 variant. ARPC2 O15144 x1, ARPC3 O15145 x1, ARPC5 O15511 x1, ARPC4 P59998 x1, ACTR2 P61160 x1, ARPC1A Q92747 x1, ACTR3B Q9P1U1 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 26655834, 32661131. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.12 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Commitment(Component):
    source = 'Assume a single ATP to ADP and phosphate commitment per complex, analogous to the ACTR3 priming proxy. After that step, pool all ACTR3B variants for filament capture, ACTB addition and MICAL2-dependent release. PMID 34106209, cells and purified proteins, supports distinct ACTR3B turnover. Paralogy supports proposed subunit combinations without resolving their individual rates.'
    precursor: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activation = parameter(0.1 / (U * T), nonnegative=True)
    prime = cycle(
        rate=activation * precursor * atp,
        per_cycle=[spend(1, precursor), spend(1, atp), form(1, competent),
                   form(1, adp), form(1, pi)], publish_extent=True,
    )


arpc2 = cell.stock(cytosol, "free_arpc2", U)
arpc4 = cell.stock(cytosol, "free_arpc4", U)
actr2 = cell.stock(cytosol, "free_actr2", U)
arpc3 = cell.stock(cytosol, "free_arpc3", U)
actr3b = cell.stock(cytosol, "free_actr3b", U)
accessory = l12_arpc5l.a[0]
base = cell.stock(cytosol, "cpx_2490_base", U)
arm = cell.stock(cytosol, "cpx_2490_arm", U)
four = cell.stock(cytosol, "cpx_2490_four", U)
core = cell.stock(cytosol, "cpx_2490_core", U)
complete = cell.stock(cytosol, "cpx_2490_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=arpc2).named("cpx_2490_arpc2_access"),
    synthesis(arpc2, 0.03 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(arpc2, 0.015 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=arpc4).named("cpx_2490_arpc4_access"),
    synthesis(arpc4, 0.03 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(arpc4, 0.015 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=actr2).named("cpx_2490_actr2_access"),
    synthesis(actr2, 0.03 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(actr2, 0.015 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=arpc3).named("cpx_2490_arpc3_access"),
    synthesis(arpc3, 0.03 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(arpc3, 0.015 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=actr3b).named("cpx_2490_actr3b_access"),
    synthesis(actr3b, 0.03 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(actr3b, 0.015 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=base).named("cpx_2490_base_access"),
    Contact(left=arpc2, right=arpc4, joined=base).named("cpx_2490_base_contact"),
    Access(pool=arm).named("cpx_2490_arm_access"),
    Contact(left=actr2, right=arpc3, joined=arm).named("cpx_2490_arm_contact"),
    Access(pool=four).named("cpx_2490_four_access"),
    Contact(left=base, right=arm, joined=four).named("cpx_2490_four_contact"),
    Access(pool=core).named("cpx_2490_core_access"),
    Contact(left=four, right=actr3b, joined=core).named("cpx_2490_core_contact"),
    Access(pool=complete).named("cpx_2490_complete_access"),
    Contact(left=core, right=accessory, joined=complete,
            on_rate=0.08 / (U * T)).named("cpx_2490_complete_contact"),
    Commitment(precursor=complete, competent=destination, atp=atp_c,
               adp=adp_c, pi=phosphate_c).named("cpx_2490_prime"),
)
start: dict[Stock, Quantity] = {
    arpc2: 0.5 * U,
    arpc4: 0.5 * U,
    actr2: 0.5 * U,
    arpc3: 0.5 * U,
    actr3b: 0.5 * U,
    base: 0 * U,
    arm: 0 * U,
    four: 0 * U,
    core: 0 * U,
    complete: 0 * U,
}


# Select individual genes in expression_sources.DETAILED or HEPATOCYTE. Only selected chains
# replace their nominal U/T supply with shared ribosome initiation and completion. A
# configured locus uses finite Pol II and export. Other messages use effective arrival.
# Original protein starts and free-chain loss are unchanged.
# One completion returns one ribosome and supplies one chain. Any delivery waits use the
# illustrative 1/T translation completion scale. Joint occurrence of the RNA and assembled
# protein in hepatocytes is unresolved.

# Human ARPC2, UniProtKB O15144, GO:0005829 cytosol (TAS). RefSeq Select NM_152862.3 has a
# matching protein length. Human Protein Atlas ENSG00000163466 reports 106.4 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth_arpc2 = expression_sources.replace_supply(
    parts, "ARPC2", arpc2, route="rapid", existing_message=True,
)
parts = expression_birth_arpc2.parts
start.update(expression_birth_arpc2.start)

# Human ARPC4, UniProtKB P59998, GO:0005829 cytosol (TAS). RefSeq Select NM_005718.5 has a
# matching protein length. Human Protein Atlas ENSG00000241553 reports 0.5 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth_arpc4 = expression_sources.replace_supply(
    parts, "ARPC4", arpc4, route="rapid", existing_message=True,
)
parts = expression_birth_arpc4.parts
start.update(expression_birth_arpc4.start)

# Human ACTR2, UniProtKB P61160, GO:0005829 cytosol (TAS). RefSeq Select NM_005722.4 has a
# matching protein length. Human Protein Atlas ENSG00000138071 reports 127.4 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth_actr2 = expression_sources.replace_supply(
    parts, "ACTR2", actr2, route="rapid", existing_message=True,
)
parts = expression_birth_actr2.parts
start.update(expression_birth_actr2.start)

# Human ARPC3, UniProtKB O15145, GO:0005829 cytosol (TAS). RefSeq Select NM_001278556.2 has a
# matching protein length. Human Protein Atlas ENSG00000111229 reports 53.4 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth_arpc3 = expression_sources.replace_supply(
    parts, "ARPC3", arpc3, route="rapid", existing_message=True,
)
parts = expression_birth_arpc3.parts
start.update(expression_birth_arpc3.start)

# Human ACTR3B, UniProtKB Q9P1U1, GO:0005856 cytoskeleton (IEA). RefSeq Select NM_020445.6
# has a matching protein length. Human Protein Atlas ENSG00000133627 reports 35.2 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Consider a cytosolic subunit en route to a cytoskeletal complex. The soluble intermediate
# is an assumption.
# Assume one cytosolic maturation wait before binding. Assume pre-existing translatable mRNA.
expression_birth_actr3b = expression_sources.replace_supply(
    parts, "ACTR3B", actr3b, route="folding", existing_message=True,
)
parts = expression_birth_actr3b.parts
start.update(expression_birth_actr3b.start)
