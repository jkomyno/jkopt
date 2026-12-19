NAME production
ROWS
 N  cost
 L  labor
 L  machine
COLUMNS
    MARKER    'MARKER'                 'INTORG'
    x1        cost      -5.0   labor    2.0
    x1        machine    3.0
    x2        cost      -4.0   labor    3.0
    x2        machine    2.0
    MARKER    'MARKER'                 'INTEND'
RHS
    rhs       labor      9.0   machine  8.0
BOUNDS
 UP bnd       x1         4.0
 UP bnd       x2         4.0
ENDATA
