# The Science: Astrometric Microlensing ("Mesolensing")

[← Back to Project Overview](../README.md) · [Results](results.md) · [Process & Pipeline](process.md) · [Acronyms](acronyms.md)

---

## 1. Einstein Angular Radius

When a foreground lens of mass $M$ at parallax $\varpi_L$ passes near the line of sight to a background source at parallax $\varpi_S < \varpi_L$, the characteristic angular Einstein radius is

$$\theta_E = \sqrt{\frac{4GM}{c^2}\,\frac{\varpi_{\mathrm{rel}}}{\mathrm{AU}}} \approx 2.854\text{ mas}\,\sqrt{\left(\frac{M}{M_\odot}\right)\left(\frac{\varpi_{\mathrm{rel}}}{1\text{ arcsec}}\right)},$$

where $\varpi_{\mathrm{rel}} = \varpi_L - \varpi_S$ is the relative lens–source parallax and $\kappa \equiv 4G / (c^2\,\mathrm{AU}) \approx 8.144\text{ mas}\,M_\odot^{-1}$.

## 2. Unblended Astrometric Deflection

Let $\boldsymbol{\beta}(t)$ be the unperturbed angular separation vector from the lens to the background source and $u(t) = |\boldsymbol{\beta}(t)| / \theta_E$ the dimensionless impact parameter. For an unresolved pair of lensed background images (when the lens and source themselves are resolved at epoch $t$ or the lens is dark), the light centroid of the background source shifts radially away from the lens by

$$\delta\theta(u) = \frac{u}{u^2 + 2}\,\theta_E.$$

Key physical properties:
* **Peak shift:** Occurs at $u = \sqrt{2}$, where $\delta\theta_{\max} = \theta_E / \sqrt{8} \approx 0.3536\,\theta_E$.
* **Slow $1/u$ tail:** Unlike photometric microlensing magnification (which falls off as $u^{-4}$ for $u \gg 1$), the astrometric shift decays only as $\delta\theta \approx \theta_E / u = \theta_E^2 / \beta$. High-proper-motion nearby lenses ("mesolenses") therefore produce measurable $\gtrsim 0.15\text{ mas}$ deflections at impact parameters of tens to hundreds of milliarcseconds, where the bright foreground lens and faint near-infrared background star remain cleanly resolved by *Roman* WFI (`110 mas/pix`) or *JWST*.

## 3. Closest-Approach Trajectory & Parallax

Neglecting annual parallactic looping in the fast initial pre-filter (and restoring exact Earth + L2 barycentric parallax in the final trajectory fit), a relative source-minus-lens offset $\Delta\mathbf{x}_0 = (\Delta\alpha^*_0, \Delta\delta_0)$ at reference epoch $t_{\mathrm{ref}}$ with relative proper motion $\Delta\boldsymbol{\mu} = (\Delta\mu_{\alpha*}, \Delta\mu_\delta)$ reaches minimum angular separation at

$$t_0 = t_{\mathrm{ref}} - \frac{\Delta\mathbf{x}_0 \cdot \Delta\boldsymbol{\mu}}{|\Delta\boldsymbol{\mu}|^2}, \qquad \beta_{\min} = \left|\Delta\mathbf{x}_0 + (t_0 - t_{\mathrm{ref}})\Delta\boldsymbol{\mu}\right|.$$

## 4. Known Systematics & Null Controls

* **Catalog false-star blends in crowded fields:** Diffraction spikes and deblended PSF wings around bright *Gaia* lenses in Roman `L4` catalogs can mimic stationary background stars. Every candidate event is checked on actual `astrocut` WFI stamps across multiple passbands (`F106`, `F129`, `F158`, `F184`, `F213`).
* **Co-moving binary companions:** A faint star at `<1''` from a high-$\mu$ *Gaia* star may be a bound physical companion ($\Delta\mu \approx 0$) rather than a stationary background source. Multi-epoch archival positions (or color–magnitude distance cuts) verify that the background source is genuinely distant ($\varpi_S \ll \varpi_L$).
