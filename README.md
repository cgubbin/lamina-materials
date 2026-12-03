# lamina-materials

Optical constitutive models for computational photonics.

[User guide](https://cgubbin.github.io/lamina-mode/packages/materials/) · [Examples](https://cgubbin.github.io/lamina-mode/showcase/) · [Rust API](https://docs.rs/lamina-materials/0.2.0/lamina_materials/)

Evaluate optical permittivity/permeability with Drude, Lorentz, Drude–Lorentz, Sellmeier, Cauchy and tabulated models. Principal-axis and constant-tensor models represent anisotropy; orientations are applied by the core stack.

Analytic models support complex evaluation where their mathematical model is defined. Tabulated optical constants are real-axis data and do not imply a physical complex continuation. Named material records carry references and validity intervals; check those before extrapolation. The canonical spectral coordinate is vacuum angular wavenumber in inverse centimetres.

The [SiC tutorial](https://cgubbin.github.io/lamina-mode/tutorials/sic/) demonstrates the corresponding Lorentz response through the Python interface. The Rust material API and Python constructors have different signatures; use the reference for your language.

```toml
[dependencies]
lamina-materials = "=0.2.0"
```

## License

MIT OR Apache-2.0; see the repository license files.

## Example: a named SiC film

```rust
use lamina_core::{
    CoordinateInput, Coordinates, InPlaneCoordinate, IncidentSide, MaterialStack,
    Polarisation, RealAxisEvaluator, Scatter2, SpectralCoordinate, Stack,
    material::Constant,
    units::{InverseLengthUnit, Length, LengthUnit},
};
use ndarray::arr0;
use num_complex::Complex64;

use lamina_materials::{database::silicon_carbide_wang_2012, MaterialRecord};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let air = Constant::new(1.0, 1.0);
    let record = silicon_carbide_wang_2012::<f64>();
    println!("{}: {}", record.name(), record.source());
    let film = record.model();
    let stack: MaterialStack<Complex64> = Stack::from_materials(air, air)
        .material_layer(film, Length::nanometres(100.0f64))
        .finalise();
    let system = Coordinates::new(
        SpectralCoordinate::VacuumWavelength(LengthUnit::Nanometre),
        InPlaneCoordinate::ParallelAngularWavenumber(InverseLengthUnit::PerCentimetre),
    );
    let input = CoordinateInput::intrinsic(system, arr0(11300.0), arr0(0.0))?;
    let response = RealAxisEvaluator::new(Scatter2::new())
        .evaluate(input, &stack, Polarisation::TransverseElectric)?;
    let power = response.power(IncidentSide::Left)?;
    let (r, t, a) = (power.reflectance()[()], power.transmittance()[()],
                     power.absorptance()[()]);
    assert!((r + t + a - 1.0).abs() < 1e-12);
    assert!(a > 0.0 && r >= 0.0 && t >= 0.0);
    println!("R = {r:.8}, T = {t:.8}, A = {a:.8}");
    Ok(())
}
```
