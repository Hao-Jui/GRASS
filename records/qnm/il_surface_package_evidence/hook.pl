use strict;
use warnings;
local $/;
my $source = <>;
$source =~ s/(  type stationary_grid\n)/  real(wp), allocatable, public :: frozen_background_jets(:,:,:,:)\n\n$1/
  == 1 or die "stationary_grid type anchor";
$source =~ s/(    allocate\(potentials\(4,6,n_s,n_mu\)\)\n)/$1    if (allocated(frozen_background_jets)) then\n      if (any(shape(frozen_background_jets) \/= shape(potentials))) error stop 'frozen jet dimensions'\n      if (maxval(abs(frozen_background_jets(:,1,:,:)-background)) > 2.e-15_wp) error stop 'frozen jet values'\n      potentials = frozen_background_jets\n      potentials(:,1,:,:) = background\n      return\n    end if\n/
  == 1 or die "background jet allocation anchor";
print $source;
