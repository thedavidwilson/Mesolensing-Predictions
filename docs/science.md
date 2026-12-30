# The Science: Astrometric Microlensing ("Mesolensing")

[← Back to Project Overview](../README.md) · [Results](results.md) · [Process & Pipeline](process.md) · [Acronyms](acronyms.md)

---

## 1. Einstein Angular Radius

When a foreground lens of mass $M$ at parallax $\varpi_L$ passes near the line of sight to a background source at parallax $\varpi_S < \varpi_L$, the characteristic angular Einstein radius is

$$\theta_E = \sqrt{\frac{4GM}{c^2}\,\frac{\varpi_{\mathrm{rel}}}{\mathrm{AU}}} \approx 2.854\text{ mas}\,\sqrt{\left(\frac{M}{M_\odot}\right)\left(\frac{\varpi_{\mathrm{rel}}}{1\text{ mas}}\right)},$$

where $\varpi_{\mathrm{rel}} = \varpi_L - \varpi_S$ is the relative lens–source parallax in milliarcseconds and $\kappa \equiv 4G M_\odot / (c^2\,\mathrm{AU}) \approx 8.144\text{ mas}\,M_\odot^{-1}$. A $1\,M_\odot$ star at $10\text{ pc}$ ($\varpi_L = 100\text{ mas}$) therefore has $\theta_E \approx 28.54\text{ mas}$.

## 2. Unblended & Luminous-Lens Astrometric Deflection

Let $\boldsymbol{\beta}(t)$ be the unperturbed angular separation vector from the lens to the background source and $u(t) = |\boldsymbol{\beta}(t)| / \theta_E$ the dimensionless impact parameter. When the foreground lens and background source are resolved at epoch $t$ (or the lens is dark), the light centroid of the background source shifts radially away from the lens by

$$\delta\theta(u) = \frac{u}{u^2 + 2}\,\theta_E.$$

Key physical properties:
* **Peak shift:** Occurs at $u = \sqrt{2}$, where $\delta\theta_{\max} = \theta_E / \sqrt{8} \approx 0.3536\,\theta_E$.
* **Slow $1/u$ tail:** Unlike photometric microlensing magnification (which falls off as $u^{-4}$ for $u \gg 1$), the astrometric shift decays only as $\delta\theta \approx \theta_E / u = \theta_E^2 / \beta$. High-proper-motion nearby lenses ("mesolenses") therefore produce measurable $\gtrsim 0.15\text{ mas}$ deflections at impact parameters of tens to hundreds of milliarcseconds, where the bright foreground lens and faint near-infrared background star remain cleanly resolved by *Roman* WFI (`110 mas/pix`) or *JWST*.
* **Luminous-lens blending:** When lens and source are unresolved within one PSF with band-dependent flux ratio $g = F_L / F_S$, the combined center-of-light shift follows Dominik & Sahu (2000):

$$\delta\theta_{\mathrm{lum}}(u, g) = \frac{\theta_E\,u}{1 + g}\,\frac{1 + g\left(u^2 + 3 - u\sqrt{u^2 + 4}\right)}{u^2 + 2 + g\,u\sqrt{u^2 + 4}},$$

which reduces to $\delta\theta(u)$ as $g \to 0$ and scales as $\delta\theta(u)/(1+g)$ at large $u$.

## 3. Closest-Approach Trajectory, L2 Parallax & 5D Covariance

Neglecting annual parallactic looping in the fast initial pre-filter, a relative source-minus-lens offset $\Delta\mathbf{x}_0 = (\Delta\alpha^*_0, \Delta\delta_0)$ at reference epoch $t_{\mathrm{ref}}$ with relative proper motion $\Delta\boldsymbol{\mu} = (\Delta\mu_{\alpha*}, \Delta\mu_\delta)$ reaches minimum angular separation at

$$t_0 = t_{\mathrm{ref}} - \frac{\Delta\mathbf{x}_0 \cdot \Delta\boldsymbol{\mu}}{|\Delta\boldsymbol{\mu}|^2}, \qquad \beta_{\min} = \left|\Delta\mathbf{x}_0 + (t_0 - t_{\mathrm{ref}})\Delta\boldsymbol{\mu}\right|.$$

Surviving candidates are then refined with exact Sun–Earth L2 barycentric parallax (scaled by $1.01007\times$ the Earth barycentric vector in `astropy`) and full 5-parameter *Gaia* astrometric covariance propagation (`ra`, `dec`, `parallax`, `pmra`, `pmdec` plus all 10 correlation coefficients), combined with *Roman* `L4` PSF centroid uncertainties and empirical lens mass uncertainties.

## 4. Known Systematics & Null Controls

* **Catalog false-star blends in crowded fields:** Diffraction spikes and deblended PSF wings around bright *Gaia* lenses in *Roman* `L4` catalogs can mimic stationary background stars. Every surviving candidate is checked for self-match rejection (`sep >= 200 mas` at the *Roman* observation epoch), clean `L4` PSF quality flags, and direct pixel-level peak-to-annulus SNR vetting on the matching *Roman* `L2` `_cal.asdf` cutout.
* **Co-moving binary companions:** A faint star at `<1''` from a high-$\mu$ *Gaia* star may be a bound physical companion ($\Delta\mu \approx 0$) rather than a stationary background source. Multi-epoch archival positions or color–magnitude distance cuts verify that the background source is genuinely distant ($\varpi_S \ll \varpi_L$).
