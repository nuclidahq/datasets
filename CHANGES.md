# Changes

## jeff40-pointwise-v3, endfbviii1-pointwise-v3, jeff40-groupwise-v3, endfbviii1-groupwise-v3

Made with rustjoy 0.8.0 (v2: 0.7.0). All values are the same as in v2.

## jeff40-groupwise-v2, endfbviii1-groupwise-v2

Adds data to the JSON files. The cross sections in the ENDF files are the same as in v1.

- The nonelastic cross section (MT=3).
- Reactions of light nuclides that the library has only as levels of (n,n'), for example (n,nd) of Li6 (MT=32).
- `isomer` in each product: the number of the isomer.

## jeff40-pointwise-v2

Corrects two errors of v1 at high energies. All other data is the same.

- Mo100, Ru101, Pd106, Nd142, Nd143, Nd144, Nd145, Sm151 and Sm152 had no points between 30 and 200 MeV. The elastic and total
  cross sections and (n,anything) were wrong there, by up to 40 %.
- The fission cross section and the total were too low over about 20 to 60 MeV for Ra223, Ra224, Ra225, Ra226, Ra228, Ac225,
  Ac226, Ac227, Th227, Th228, Th229, Th230, Th233, Th234, U239, U240, U241, Np238, Np239, Pu237, Pu243, Pu244, Pu246, Bk248 and
  Es252. For example, fission of Ra223 at 195 MeV was 0.05 b, and is now 0.92 b.

## endfbviii1-pointwise-v2

Corrects one error of v1. All other data is the same.

- Al27 had no points between 59 and 150 MeV. The elastic and total cross sections were wrong there, by up to 30 %.
