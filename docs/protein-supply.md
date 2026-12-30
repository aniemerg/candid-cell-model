# Following a protein through the shared cell

In [the shared cell](../runs/shared_cell.py), the amount a reaction reads as its enzyme can depend on ribosomes, assembly partners, cofactors and protein loss. These examples follow the same inventory across files. They describe the equations as written. No trajectory or fit to a whole cell has been established.

## How an EZH1 molecule can change an H3K27 site

1. [EZH1 delivery](../runs/contributions/bl_polycomb_ezh1.py) starts with a representative message. A ribosome held during translation is unavailable for other messages. Completion returns the ribosome and releases one precursor. Loss can intercept it before two delivery steps bring a chain into the nucleus.
2. [Assembly](../runs/prc2_assembly.py) takes one free nuclear EZH1, one [MTF2](../runs/contributions/bl_polycomb_mtf2.py) and one common partner set. The same set can instead enter the EZH2 complex with [PHF19](../runs/contributions/bl_polycomb_phf19.py). Dissociation returns the constituents. With all sets occupied, more free EZH1 alone cannot create another writer.
3. The standard cell treats methylated sites as one state. The alternative `runs.shared_cell.donor_limited()` substitutes [three transfers](../runs/prc2_transfers.py) for each of those writers. A site can pass from unmarked through mono- and dimethyl states to the terminal mark. Each step consumes one nuclear SAM, releases one SAH and retains the catalyst. Different writers can act on the same site in succession. The last-step feedback is an illustrative difference between the two variants.
4. [KDM6A](../runs/methylation.py) draws on the same terminal sites. A molecule bound into an [MLL3 or MLL4 complex](../runs/contributions/l04_mll3_partners.py) leaves the free enzyme pool. In the standard cell the free enzyme performs a pooled erasure. In the donor-limited cell [free KDM6A](../runs/kdm6a_oxidation.py) competes for oxygen and 2-oxoglutarate. Each oxidation removes one methyl group, releases formaldehyde, succinate and carbon dioxide, and leaves the site available in the next lower state. The oxygen dependence transfers an apparent midpoint from a [purified catalytic domain](https://pmc.ncbi.nlm.nih.gov/articles/PMC7336390/).

For the donor-limited case, the sum of the two `third` extents counts terminal additions by these two writers. It need not equal the change in terminal sites. Other writers and demethylases also act. Pre-existing enzyme and marks can mask changes in new protein supply.

## Where the other ingredients come from

Calling `runs.shared_cell.exchanging_partners()` adds [reversible exchange](../runs/contributions/bl_prc2_partners.py) to the donor-limited case. A pair of SUZ12 and RBBP7 can acquire EPOP and EED. The completed set is the same amount the two writers take during assembly. The initial set already contains one EED in this approximation. Releasing it lets EED enter a new set. Free subunits can also be occupied elsewhere. For example, RBBP7 bound to histone tails cannot join SUZ12. The assumed assembly order is one way to reserve the partners.

The methyl donor is made by [MAT2A](../runs/contributions/l10_mat2a.py). Its translated precursor passes through two waits before nuclear assembly. A dimer supplies two active site equivalents. Methionine and ATP can then form SAM, phosphate and pyrophosphate. SAM slows its own production in this model. Transferring its methyl group to histone leaves SAH. This connects ribosome use to both enzyme supply and methyl donor supply.

## How the mark can reach another gene

Follow the proposed feedback from H3K27 to [chromatin access](../runs/accessibility.py). The pooled PRC1 law lets terminal H3K27 methylation raise the rate of H2AK119 ubiquitination. The resulting `h2aub` increases the demand to move open chromatin into the closed pool. Fewer open sites lower the common recruitment factor in [coding transcription](../runs/transcript_production.py). That factor acts on both GMPS and EZH1. This is a population-average coupling. It supplies no evidence that a particular PRC2 particle targets the GMPS promoter.

In the donor-limited cell, [PRC1](../runs/contributions/bl_h2a_write_7544.py) must bind a charged UBE2E1. Transfer returns discharged E2 and leaves the ubiquitin on H2A. [BAP1–ASXL1](../runs/contributions/bl_h2a_erase_414.py) can remove that ubiquitin and return it to the pool used to charge E2. A reversible encounter can end before transfer. Count transfers and hydrolyses to follow the mark. Counting every encounter as a new mark would overstate writing.

These handles separate the steps when inspecting a result from the same cell. Here `ezh1` refers to [bl_polycomb_ezh1](../runs/contributions/bl_polycomb_ezh1.py), `gmps` to [l10_gmps](../runs/contributions/l10_gmps.py), and `cell` to [shared_cell](../runs/shared_cell.py).

| Quantity | What it counts |
| --- | --- |
| `ezh1.entry.recruit.total` | Admissions to paused transcription, including polymerases still in flight |
| `ezh1.translation.complete.extent` | Completed EZH1 chains, before precursor losses or nuclear entry |
| `cell.free1` and `cell.bound1` | Free nuclear EZH1 and assembled EZH1–PRC2 at that instant |
| `cell.marked` and `cell.h2aub` | Current marks on two separate histone site pools |
| `cell.accessibility.opened` | Availability signal shared by coding loci |
| `gmps.expression_birth.entry.recruit.total` | GMPS transcription starts under the default detailed supply |
| `gmps.active` | GMPS site equivalents already able to consume XMP |

The cumulative quantities can keep increasing while an instantaneous pool falls. A delayed response in the last row could reflect translation, pairing or loss after a change in the first row. ATP, shared ribosomes and other chromatin reactions provide additional connections.

## How coding messages compete

[Transcript parameters](../runs/transcript_parameters.py) select a representative coding record. For a selected gene with explicit expression, [transcription](../runs/transcript_production.py) replaces direct message arrival. Initiation removes a polymerase from a common pool. The full span, including introns, sets the mean elongation time. Completion releases the polymerase. Some precursors then hold U2 until processing finishes. Intronless messages skip U2. Export can hold an NXF1–NXT1 pair until cytosolic delivery.

The initial amount of mature message is a separate choice. It can support immediate translation before the first new transcript arrives. A common ten minutes per T converts the borrowed speeds and half-lives in these modules. It does not calibrate the rest of the cell.

For EZH1 the selected 44,766 nt span implies a mean elongation wait of 29.84 minutes at the illustrative 1.5 kb/min. Only 4,633 nt remain in the mature transcript. The separate cytosolic inactivation term uses a 5.56 h half-life borrowed from endothelial cells. These numbers describe different steps. For other loci with a nonzero terminal window, some RNA can finish splicing before polymerase release, subject to available U2. That fraction skips the remaining processing wait.

## What the polymerase takes from the cell

The standard transcription route assumes buffered nucleotide supplies. To expose competition, set [`transcript_substrates.USE_NTP`](../runs/transcript_substrates.py) to `frozenset({"EZH1", "GMPS"})` before building the cell. This example assumes fast exchange with the [cytosolic pools](../runs/nucleotide_pools.py). These estimates include introns.

| Primary transcript | ATP used | CTP used | GTP used | UTP used | Pyrophosphate released |
| --- | ---: | ---: | ---: | ---: | ---: |
| EZH1 | 12,213 | 10,170 | 10,170 | 12,213 | 44,765 |
| GMPS | 22,444 | 14,242 | 14,242 | 22,443 | 73,370 |

The first triphosphate starts the RNA. Every subsequent incorporation releases one pyrophosphate. The GMPS route pays in two installments, at `proceed` and at completion. A polymerase in the second stage has already paid the first installment. Export incurs no second charge. ATP also serves the GMPS protein when it makes GMP from XMP.

The amounts by base are estimates from [UCSC five-base GC percentages](https://genome.ucsc.edu/cgi-bin/hgc?c=chr7&db=hg38&g=gc5BaseBw&l=155799528&r=155812871). The assumed split within GC and AU can miss strand bias. The [Pol II midpoint](https://elifesciences.org/articles/00971) comes from yeast. Each reaction accounts for an entire segment at once, so even a small flux of transcripts can make a large demand on the model's initial nucleotide amounts. The selected speed is a request before allocation to competing uses.

## When a message stops serving as a template

One example is [MTF2](../runs/contributions/bl_polycomb_mtf2.py), a partner of EZH1. Once its message becomes inactive, two routes compete for it. At 1 U of free DCP2, the [illustrative split](../runs/decapping_targets.py) gives a quarter of the initial demand to decapping. Capture removes one free DCP2. [Cap removal](../runs/message_clearance.py) returns it and releases methyl-GDP and an RNA body. Digestion holds one XRN1 for a mean 4,075 / 38 ≈ 107 seconds under the selected assumptions. Other messages draw from those same free enzyme pools.

This competition affects the backlog of inactive RNA. Inactivation has already removed the message from translation. More free XRN1 alone cannot shorten the lifetime of an active template through this route. The alternate route removes the inactive RNA without tracking digestion products.

## GMPS connects expression to the purine pools

Start in [l10_gmps.py](../runs/contributions/l10_gmps.py). The `expression_birth` object delivers **unassembled GMPS chains**. A completed chain frees a ribosome. It cannot aminate XMP yet.

1. [Expression](../runs/expression_sources.py) selects exactly one source for the chain. GMPS uses the detailed route by default.
2. [Assembly](../runs/oligomerization.py) consumes two free chains. For GMPS the active amount counts chains in dimers, so one dimer adds two active equivalents. Dissociation returns both. Free-chain loss competes with pairing.
3. `XmpAmination` reads the resulting `active` pool. Its glutamine route spends XMP, glutamine and ATP, forming GMP, glutamate, AMP and pyrophosphate. The alternative ammonia route uses the same limited enzyme capacity. Both leave the catalyst available.

The original mature supply at time zero is still present. Reducing transcript production can first affect new chains while already assembled enzyme continues to act.

For a length-based alternative, select GMPS in [`elongation_parameters.USE_LENGTH`](../runs/elongation_parameters.py) before building the cell. At the borrowed reporter speed of 10 residues/s, its 693 residues give a mean of 69.3 seconds holding a ribosome. The original wait was 1 T, here taken as 600 seconds. Use `SCALE = "polr2a"` to compare all selected genes at 13.8 residues/s. Neither speed was measured on GMPS. Only the completion rate changes. The available ribosomes, message supply and dimerization still constrain the resulting activity.

## Four constraints on activity

| Constraint | Where to look | What changes downstream |
| --- | --- | --- |
| A cofactor can limit activation | [PKLR](../runs/contributions/l10_pyruvate.py) and [magnesium loading](../runs/contributions/bl_cof_pklr.py) | Incoming protein is unloaded. Loading draws from shared magnesium. Dissociation and loaded-site retirement return it. Loaded sites consume PEP in the pyruvate kinase reactions. |
| Two substrates compete for one enzyme | [PDE3A](../runs/contributions/bl_kin_pde3a.py) | cAMP and cGMP enter a common saturation denominator. At fixed enzyme and cAMP, raising cGMP lowers the requested cAMP flux. Products feed the existing AMP and GMP pools. |
| A protein can have multiple names | [DNAJC10 maturation](../runs/contributions/bl_ost_dnajc10.py) and [ERdj5 activity](../runs/contributions/l02_erp18.py) | Both products of the tracked glycan window can enter the same ERdj5 stock. Available ERdj5 and reduced glutathione govern how many disulfide-locked clients become eligible for disposal. The initial client pool is empty. |
| Folding can affect later folding | [ERO1A maturation](../runs/contributions/bl_fold_ero1a.py) and [PDI recycling](../runs/contributions/bl_ero1a_feedback.py) | ERO1A itself enters the folding machinery. Once activated, it uses oxygen to reoxidize PDI and produces peroxide. Other chains can then use the available oxidized PDI. |

## What a measured protein lifetime changes

For [ACOX1](../runs/contributions/l05_catalase.py), the peroxisomal oxidase, select `ACOX1` in [`protein_lifetimes.USE_REFERENCE`](../runs/protein_lifetimes.py). The original synthesis of 0.1 U/T and loss coefficient of 0.1/T balance at 1 U. The [alternative](../runs/protein_lifetime_data.py) converts two hepatocyte half-lives, 53.573 and 56.111 hours, into separate first-order rates and averages them. At ten minutes per T this gives about 0.00211/T. Rescaling the nominal supply to 0.00211 U/T preserves that isolated balance. The transferred lifetime changes how quickly the oxidase replenishes. The same oxidase still consumes oxygen and acyl-CoA and produces peroxide.

This distinction matters for a comparison. Starting exactly at the isolated balance with an unchanged input gives the same amount indefinitely. Separation requires a change in supply, a different starting amount or a competing process. [Whole-protein turnover data](https://pubmed.ncbi.nlm.nih.gov/29449567/) cannot tell us the lifetime of a free active site by themselves.

Select a gene in `protein_lifetimes.USE_ORIGINAL` to restore its prior rates. This takes precedence over `USE_REFERENCE`. A measured RNA input or an explicit translation route can still change how many chains arrive.

For [CCT3](../runs/contributions/l01_cct5.py), the alternative profile makes early loss compete with acquisition of competence. At the [borrowed RPE-1 rates](https://pubmed.ncbi.nlm.nih.gov/27720452/), the fraction reaching the competent pool is 0.311 / (0.581 + 0.311), about 35%. Only those survivors can complete a ring lacking CCT3. This interpretation of the fitted early stage is a hypothesis. It is not a measurement of the fraction of human CCT3 that folds successfully.

## Choosing what to resolve

Configure the desired sets in a fresh construction **before** loading the contributions. Changing a set on an already assembled cell leaves the existing components in place.

- [`expression_sources.DETAILED`](../runs/expression_sources.py) replaces selected positive protein supplies with explicit messages and ribosome demand. Other positive sources can remain effective arrivals. An empty conditional source still needs a message or a drive. A biochemical route can be present with no initial flux.
- [`expression_sources.HEPATOCYTE`](../runs/expression_hepatocytes.py) uses relative hepatocyte RNA levels for eligible genes. It takes precedence over the nominal drive. The illustrative mapping is one U of available RNA per million nCPM, with the original whole-transcriptome denominator. An undetected or unmatched gene provides no input in this scenario. Neither observation proves absence of protein.
- Some cohorts, including PDE3A and DNAJC10, already use explicit translation independently of those sets. The supplied initial protein, current mRNA and engaged ribosomes are three different quantities.

Use a small selection of positive sources when studying competition. The original effective arrivals required no ribosomes. Replacing all arrivals together changes demand relative to a small shared supply. No tissue-specific balance follows from this choice.

## Units and interpretation

One U is an illustrative amount. The owner defines whether it counts molecules, chain equivalents or complete particles. A rate in U/T is an amount flux. A rate in inverse T is a hazard. A measured concentration becomes an amount only through the stated local scaling assumption.

The shared cell mixes evidence from different tissues and experimental systems. Imported quantities constrain a particular step. They do not calibrate every other process, compartment volume, start or cell-wide clock. Source identifiers, transfer assumptions and unresolved choices are recorded in the modules that use them.
