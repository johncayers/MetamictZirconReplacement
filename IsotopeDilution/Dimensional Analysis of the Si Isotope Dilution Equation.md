# Dimensional Analysis of the Si Isotope Dilution Equation

Nov 17, 2026 · @John Ayers

The units cancel to leave molecules of metamict zircon dissolved, which equals molecules of hydrothermal zircon formed (m\_hz) under 1:1 replacement.

```latex
m_{hz}=\frac{C^{Si}_{SiO_2}\,m_{SiO_2}\,\left(X^{29}_{SiO_2}-R_{hz}X^{28}_{SiO_2}\right)}{C^{Si}_{mz}\,\left(R_{hz}X^{28}_{mz}-X^{29}_{mz}\right)}
```

## Units of each variable

The X terms are atom fractions of total Si, so they carry units of isotope atoms per Si atom even though they are usually called dimensionless.

| Variable | Meaning | Units |
| --- | --- | --- |
| m\_hz | Hydrothermal zircon formed | molecules hz |
| m\_SiO₂ | SiO₂ dissolved | molecules SiO₂ |
| C\_SiO₂^Si | Si in SiO₂ | atoms Si / molecule SiO₂ |
| C\_mz^Si | Si in metamict zircon | atoms Si / molecule mz |
| X^29 (either reservoir) | Atom fraction of ²⁹Si | atoms ²⁹Si / atoms Si |
| X^28 (either reservoir) | Atom fraction of ²⁸Si | atoms ²⁸Si / atoms Si |
| R\_hz | Isotope ratio in hz | atoms ²⁹Si / atoms ²⁸Si |

## Step 1: the bracketed terms

Each bracket is a difference, so both terms must have the same units. The ratio R converts a ²⁸Si fraction into a ²⁹Si fraction, and the ²⁸Si cancels:

```latex
R_{hz}X^{28}=\frac{\text{atoms }{}^{29}\text{Si}}{\cancel{\text{atoms }{}^{28}\text{Si}}}\times\frac{\cancel{\text{atoms }{}^{28}\text{Si}}}{\text{atoms Si}}=\frac{\text{atoms }{}^{29}\text{Si}}{\text{atoms Si}}
```

This matches the units of X²⁹, so the subtraction is valid:

```latex
X^{29}-R_{hz}X^{28}\;\to\;\frac{\text{atoms }{}^{29}\text{Si}}{\text{atoms Si}}
```

The same holds for the denominator bracket, R\_hz X\_mz^28 − X\_mz^29.

## Step 2: the numerator

The numerator is the excess ²⁹Si atoms contributed by the dissolved SiO₂ relative to the hz composition. Molecules of SiO₂ cancel first, then Si atoms:

```latex
C^{Si}_{SiO_2}\,m_{SiO_2}\left(\ldots\right)=\frac{\text{atoms Si}}{\cancel{\text{molecule SiO}_2}}\times\cancel{\text{molecules SiO}_2}\times\frac{\text{atoms }{}^{29}\text{Si}}{\text{atoms Si}}=\text{atoms }{}^{29}\text{Si}
```

## Step 3: the denominator

The denominator is the ²⁹Si deficit per molecule of metamict zircon dissolved. Si atoms cancel:

```latex
C^{Si}_{mz}\left(\ldots\right)=\frac{\cancel{\text{atoms Si}}}{\text{molecule mz}}\times\frac{\text{atoms }{}^{29}\text{Si}}{\cancel{\text{atoms Si}}}=\frac{\text{atoms }{}^{29}\text{Si}}{\text{molecule mz}}
```

## Step 4: the ratio

The ²⁹Si cancels, leaving molecules of mz:

```latex
m_{hz}=\frac{\cancel{\text{atoms }{}^{29}\text{Si}}}{\cancel{\text{atoms }{}^{29}\text{Si}}\,/\,\text{molecule mz}}=\text{molecules mz}
```

Because replacement is assumed to be one molecule of mz for one molecule of hz (both ZrSiO₄), molecules mz = molecules hz, so m\_hz is in **molecules**.

## Notes

- **Any consistent amount unit works.** If m\_SiO₂ is in moles, the molecule units become moles throughout (C is then mol Si per mol compound, still 1 for both phases) and m\_hz comes out in moles. The Avogadro conversion is optional.
- **C = 1 for both phases** because each SiO₂ and each ZrSiO₄ contains one Si atom. They stay in the equation to keep the units explicit, and would not be 1 for a phase with more Si per formula unit.
- **The 1:1 assumption is the only link between mass balance and the result.** The equation gives molecules of mz dissolved. Setting that equal to m\_hz relies on Zr and Si being conserved between dissolution and reprecipitation.
- **Sign check:** the numerator and denominator brackets have the same sign when R\_hz lies between R\_mz and R\_SiO₂, so m\_hz is positive. This tests your measured R\_hz.
