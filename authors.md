# Authors and Citation

## Authors

- **Pedro Baltazar**. Author, maintainer, copyright holder.

- **D. E. Shaw Research**. Copyright holder.  
  Random123 library, src/Random123/

- **Los Alamos National Security, LLC**. Copyright holder.  
  Random123 compiler feature headers,
  src/Random123/features/pgccfeatures.h and xlcfeatures.h

- **Doug Whiting**. Contributor.  
  Skein/Threefish reference code (public domain) from which
  src/Random123/threefry.h is derived

- **NumPy Developers**. Contributor, copyright holder.  
  ziggurat tables, src/numpyzig/, and the ziggurat sampler in
  src/zurand_engine.h derived from random_standard_normal()

- **Sun Microsystems, Inc.**. Contributor, copyright holder.  
  fdlibm exp() and log1p(), src/zurand_fdlibm.h

- **Christopher D. McFarland**. Contributor, copyright holder.  
  modified ziggurat (fast_prng), from which
  tools/generate-mcfarland-tables.py and rng_normal(method =
  'mcfarland') derive

- **David Blackman**. Contributor.  
  xoshiro256++ reference implementation (public domain)

- **Sebastiano Vigna**. Contributor.  
  xoshiro256++ reference implementation (public domain)

## Citation

Source:
[`DESCRIPTION`](https://github.com/pedrobtz/zurand/blob/main/DESCRIPTION)

Baltazar P (2026). *zurand: Fast Stateless Random Number Generation*. R
package version 0.1.0, <https://pedrobtz.github.io/zurand/>.

    @Manual{,
      title = {zurand: Fast Stateless Random Number Generation},
      author = {Pedro Baltazar},
      year = {2026},
      note = {R package version 0.1.0},
      url = {https://pedrobtz.github.io/zurand/},
    }
