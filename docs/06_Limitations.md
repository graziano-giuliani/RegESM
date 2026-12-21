# Chapter 6: Limitations

## 6.1 Configurations

This branch is developed and tested only with **RegCM**, **MITgcm** and **CHyM**. **WRF**, **ROMS**, **HD** and **WAM** are **untested**: their interfaces come from the original RegESM and have not been compiled or run with the models after the changes of this branch. See the [README](../README.md).

## 6.2 Conservation of the exchange fields

The recommended way to conserve the fluxes and the runoff is the conservative interpolation, types **conserv** and **conserv2** of the exchange field table (see Note 2). The older method is the correction of the global integral, activated by the last column of the table. In this case, a customized version of the conservation algorithm is implemented. In this case, the conservation algorithm ensures that the global integral of the source and destination fields (over the matched regions) will remain same but it does not guarantee local conservation of the exchange fields. It just applies the difference of the global integral of source and destination fields to the destination field across the domain.

The implemented conservation algorithm works as following:

1. The algorithm finds the matched grid points between the model components (atmosphere and ocean models).
2. It calculates the global integral of the source and destination fields
3. It calculates the difference of the global integrals (destination – source)
4. Then, it calculates the unit difference (by dividing the difference to the total surface area in the destination grid)
5. Then, it applies the unit difference to each grid cell

**Note 1:** The first-order conservative interpolation (**conserv**) might create artifacts (square like shapes in the destination field) in the interpolation when the ration between grid resolution of components is high (i.e. 50 km ATM and 5-7km in **OCN**). The second-order one (**conserv2**) is smoother, but can give values outside the range of the source data.

**Note 2:** The conservative interpolation types (**conserv** and **conserv2**) conserve the fluxes locally, on the sea area which the two models have in common, and do not need this correction. The current conservation algorithm (It can be defined in the exchange field table for each variable separately) only supports data exchange between atmosphere and ocean components (**ATM-OCN** and **OCN-ATM**) when extrapolation is activated.

## 6.3 River routing on one process

**CHyM** runs on a single process: the last one of the ocean model, or its own one if the RTM value of **PETs** is 1 in **concurrent** mode.
