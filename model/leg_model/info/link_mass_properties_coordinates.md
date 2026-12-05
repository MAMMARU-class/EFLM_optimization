# Coordinates used in `link_mass_properties.csv`

The 2D model uses X and Z coordinates and rotation about Y. Values in the CSV are converted directly from the supplied CAD mass-property reports: g to kg, mm to m, and g mm² to kg m² (factor 10⁻⁹). The inertia column uses `Iyy` about the center of mass.

The CAD reports do not explicitly state the position and orientation of each link's joint origin. The CSV therefore assumes that each reported CAD X/Z coordinate already uses the link frame described by `link_origin` and `local_x_direction`. Confirm this frame alignment against the CAD assembly before relying on the COM coordinates in a simulation. If an origin or axis differs, transform the COM coordinates and rotate the inertia tensor into the link frame.
