# Checks

Every nuclide of a release has these checks of its ENDF files. The results are in the report
(`<release>-report.pdf`), and in `<release>-checks.json` for programs, with the ID of the check.

- **passed:** the data agrees with the check.
- **failed:** it does not. The report says where. Usually this is a problem of the original evaluation. We do not change
  the data, and it does not stop a release.
- **not used:** the check is not for this nuclide. For example, it has no fission.

The number in brackets is the limit. A check with a limit is a warning to look at the data, and not a proof of an error.
R is the radius of the nucleus, and ƛ the wave length of the neutron divided by 2π.

The build of the cross sections also compares every line of data with the output of rustjoy. A difference there, or a file
that is not valid ENDF-6, stops the release.

## Pointwise

| Group | Check | What is correct | ID |
|---|---|---|---|
| Format | ENDF-6 format | endf-parserpy (IAEA) can read the file with its strict settings, and the line numbers and the list of reactions are correct | `endf_format` |
| Format | Nuclide, mass, temperature | The header has the nuclide and the temperature of the file, and the mass agrees with the mass number within 0.25 u | `identity` |
| Format | Order of the energies | The energies increase, with at most two equal energies (a step) | `energies` |
| Format | Energy range | The total is from 0.00001 eV to the highest energy in the header, and no reaction goes over it | `energy_range` |
| Format | Same reactions | The files of all the temperatures have the same reactions | `same_reactions` |
| Values | No negative values | No cross section is less than zero | `not_negative` |
| Values | Total and elastic more than zero | The total and the elastic cross section are more than zero at all the energies | `total_positive` |
| Values | No part more than the total | No reaction is more than the total (0.5 %). Not for MT=201 to 207, which count particles | `parts_of_total` |
| Sums | Total | The total is the sum of all the reactions (0.5 %) | `balance` |
| Sums | Levels | (n,n'), (n,2n), fission, (n,p), (n,d), (n,t), (n,h) and (n,α) are the sums of their levels (0.5 %) | `levels` |
| Conservation of energy | Thresholds | A reaction that needs energy is zero below its threshold, which is calculated from its Q value and the mass (0.1 %) | `thresholds` |
| Conservation of energy | Order of the levels | Each level of (n,n') needs more energy than the level before it | `level_order` |
| Conservation of energy | Light particles | The Q values of reactions with the same product nucleus, for example (n,d) and (n,np), differ by the binding energy of the light particle (0.05 MeV) | `light_particles` |
| Conservation of energy | Neutrons out | (n,γ), (n,2n), (n,3n), ... each need more energy than the one before | `neutrons_out` |
| Conservation of energy | Energy of fission | The Q value of fission is from 140 to 240 MeV | `fission_energy` |
| Conservation of energy | Neighbour nuclides | The Q value of (n,γ) of a nuclide agrees with (n,2n) of the nuclide with one more neutron (0.2 MeV) | `neighbours` |
| Limits of quantum mechanics | Largest reaction cross section | Total without elastic is not more than π(R + ƛ)², with R the radius of the nucleus and ƛ the wave length of the neutron. From 1 eV, with 3ƛ for the resonances of p and d waves (0 K) | `reaction_limit` |
| Limits of quantum mechanics | Smallest elastic cross section | Elastic is not less than total² / 4π(R + ƛ)²: a nucleus that absorbs also scatters (0 K) | `elastic_limit` |
| Slow neutrons | 1/v law | Reactions that give energy are proportional to 1/v below 0.0001 eV (0 K) | `one_over_v` |
| Slow neutrons | Elastic below 0.0001 eV | The elastic cross section is constant below 0.0001 eV (0 K) | `slow_elastic` |
| Temperature | Doppler broadening | Elastic, fission and (n,γ) agree with a separate calculation of the broadening from the data at 0 K, at 36 energies and the 12 highest resonances (2 %) | `doppler` |
| Temperature | Resonance integral | The resonance integral of fission and (n,γ), from the lowest point between 0.1 and 5 eV to 0.1 MeV, does not change with the temperature (2 %) | `resonance_integral` |
| Temperature | Resonance peaks | The highest resonance of (n,γ) does not increase with the temperature (0.5 %) | `peaks_fall` |
| Temperature | Integral over 1 MeV | The integral of each reaction over 1 MeV does not change with the temperature (0.5 %) | `fast_same` |
| Fast neutrons | Total at 14 MeV | The total agrees with a black disc of the size of the nucleus, 2π(R + ƛ)² with R = 1.4 A^(1/3) fm (30 %, from A = 20) | `fast_total` |
| Fast neutrons | Reactions at 14 MeV | Total without elastic agrees with the same disc, π(R + ƛ)² (30 %, from A = 20) | `fast_reactions` |
| Fast neutrons | (n,γ) at 14 MeV | (n,γ) is from 0.05 to 10 mb (from A = 20) | `fast_capture` |

## Groupwise

| Group | Check | What is correct | ID |
|---|---|---|---|
| Format | ENDF-6 format | endf-parserpy (IAEA) can read the file with its strict settings, and the line numbers and the list of reactions are correct | `endf_format` |
| Format | Nuclide, mass, temperature | The header has the nuclide and the temperature of the file, and the mass agrees with the mass number within 0.15 u | `identity` |
| Format | Energy range | No reaction goes over the highest energy in the header | `highest_energy` |
| Values | No negative values | No cross section is less than zero | `not_negative` |
| Values | Total and elastic more than zero | The total and the elastic cross section are more than zero in all the groups | `total_positive` |
| Values | No part more than the total | No reaction is more than the total (0.5 %) | `parts_of_total` |
| Sums | Total | The total is the sum of all the reactions (0.5 %) | `balance` |
| Sums | Levels | (n,n'), (n,2n), fission, (n,p), (n,d), (n,t), (n,h) and (n,α) are the sums of their levels (0.5 %) | `levels` |
| Sums | Isomers | The production of all the states of a product (MF=10) is not more than the reaction (1 %) | `isomers` |
| Conservation of energy | Thresholds | A reaction that needs energy is zero in the groups below its threshold, which is calculated from its Q value and the mass (0.1 %) | `thresholds` |
| Conservation of energy | Order of the levels | Each level of (n,n') needs more energy than the level before it | `level_order` |
| Conservation of energy | Light particles | The Q values of reactions with the same product nucleus, for example (n,d) and (n,np), differ by the binding energy of the light particle (0.05 MeV) | `light_particles` |
| Conservation of energy | Neutrons out | (n,γ), (n,2n), (n,3n), ... each need more energy than the one before | `neutrons_out` |
| Conservation of energy | Energy of fission | The Q value of fission is from 140 to 240 MeV | `fission_energy` |
| Conservation of energy | Neighbour nuclides | The Q value of (n,γ) of a nuclide agrees with (n,2n) of the nuclide with one more neutron (0.2 MeV) | `neighbours` |
| Heating, damage and gas | Gas production | The production of p, d, t, h and α (MT=203 to 207) is not less than the sum of the reactions that make them (1 %) | `gas_production` |
| Heating, damage and gas | Sum of the heating | The heating (MT=301) is the sum of elastic (302) and nonelastic (303) (1 %) | `heating_sum` |
| Heating, damage and gas | Heating and damage not negative | The heating (MT=301), its kinematic limit (443) and the damage (444) are not less than zero | `heating_positive` |
| Limits of quantum mechanics | Largest reaction cross section | Total without elastic is not more than π(R + ƛ)², with R the radius of the nucleus and ƛ the wave length of the neutron. From 1 eV, with 3ƛ for the resonances of p and d waves | `reaction_limit` |
| Slow neutrons | 1/v law | Reactions that give energy are proportional to 1/v below 0.0001 eV | `one_over_v` |
| Fast neutrons | Total at 14 MeV | The total agrees with a black disc of the size of the nucleus, 2π(R + ƛ)² with R = 1.4 A^(1/3) fm (30 %, from A = 20) | `fast_total` |
| Fast neutrons | Reactions at 14 MeV | Total without elastic agrees with the same disc, π(R + ƛ)² (30 %, from A = 20) | `fast_reactions` |
| Fast neutrons | (n,γ) at 14 MeV | (n,γ) is from 0.05 to 10 mb (from A = 20) | `fast_capture` |

## Decay data

| Group | Check | What is correct | ID |
|---|---|---|---|
| Format | ENDF-6 format | endf-parserpy (IAEA) can read the file with its strict settings, and the line numbers and the list of sections are correct | `endf_format` |
| Format | Nuclide, mass | The header has the nuclide of the file, and the mass agrees with the mass number within 0.25 u | `identity` |
| Values | Half-life | A nuclide that is not stable has a half-life and a decay mode | `half_life` |
| Values | Daughters | All the daughters are in the library | `daughters` |
| Sums | Branching ratios | The sum of the branching ratios is 1 (0.001) | `branching` |
| Conservation of energy | Q values | No Q value is negative | `decay_energy` |
| Conservation of energy | Mean energies | The mean energies of the radiation are together not more than the mean Q value (5 % and 1 keV) | `mean_energies` |

## Fission yields

| Group | Check | What is correct | ID |
|---|---|---|---|
| Format | ENDF-6 format | endf-parserpy (IAEA) can read the file with its strict settings, and the line numbers and the list of sections are correct | `endf_format` |
| Format | Nuclide, mass | The header has the nuclide of the file, and the mass agrees with the mass number within 0.25 u | `identity` |
| Values | No negative values | No yield is less than zero | `yields_not_negative` |
| Values | Cumulative yields | No cumulative yield is less than the independent yield (0.1 %) | `cumulative_yields` |
| Sums | Two fragments | The sum of the independent yields is 2 (0.002), without the products up to A = 4 | `two_fragments` |
| Sums | Protons | The products together have the protons of the nucleus (0.1) | `protons` |
| Sums | Neutrons | The neutrons that are not in the products are from 1.5 to 5.5 for one fission | `fission_neutrons` |
