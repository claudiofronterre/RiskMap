# *Anopheles* mosquitoes in Southern Cameroon

Numbers of *Anopheles gambiae* and *Anopheles coluzzii* identified among
the mosquitoes collected at 116 locations in Southern Cameroon where
*An. gambiae* was found. The data are a subset of a database compiled
from published and unpublished studies, and do not record how the
mosquitoes were collected or with what effort.

## Usage

``` r
data(anopheles)
```

## Format

An sf object with 116 rows and 6 variables:

- Locality:

  Name of the place of the sampled location.

- An.coluzzii:

  number of *Anopheles coluzzii* identified at the location.

- An.gambiae:

  number of *Anopheles gambiae* identified at the location, never zero.

- Total:

  sum of `An.coluzzii` and `An.gambiae`.

- elevation:

  Elevation in meters of the sampled location.

- geometry:

  Simple feature geometry (POINT) giving the sampling coordinates in
  metres

## Source

Tene Fossog, B., Ayala, D., Acevedo, P., Kengne, P., Ngomo Abeso Mebuy,
I., Makanga, B., et al. (2015) Habitat segregation and ecological
character displacement in cryptic African malaria mosquitoes.
*Evolutionary Applications*, 8 (4), 326-345.

## Details

The coordinate reference system is WGS 84 / UTM zone 32N (EPSG:32632),
which distorts distances by less than 0.1% over the data.
