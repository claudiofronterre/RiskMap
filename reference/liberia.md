# River blindness in Liberia

Numbers of people examined for onchocercal nodules, and of those with
palpable nodules, in 90 villages across Liberia, from the surveys of the
Rapid Epidemiological Mapping of Onchocerciasis (REMO).

## Usage

``` r
data(liberia)
```

## Format

A data frame with 90 rows and 7 variables:

- lat:

  latitude of the sampled villages.

- long:

  longitude of the sampled villages.

- ntest:

  number of people examined for nodules.

- npos:

  number of people with palpable nodules.

- elevation:

  the elevation in meters of the sampled village.

- log_elevation:

  the log-transformed elevation in meters of the sampled village.

- coast_km:

  distance in kilometres from the village to the nearest coastline,
  computed from the Natural Earth 1:10 million coastline.

## Source

Zouré, H. G. M., Noma, M., Tekle, Afework, H., Amazigo, U. V., Diggle,
P. J., Giorgi, E., and Remme, J. H. F. (2014). The Geographic
Distribution of Onchocerciasis in the 20 Participating Countries of the
African Programme for Onchocerciasis Control: (2) Pre-Control Endemicity
Levels and Estimated Number Infected. *Parasites & Vectors*, 7, 326.

## Details

`coast_km` is the distance on the sphere to the nearest line of the
Natural Earth 1:10 million coastline, which is in the public domain,
computed with sf by `data-raw/liberia.R` in the source repository.
