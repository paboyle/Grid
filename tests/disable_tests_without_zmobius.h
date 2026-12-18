#include <Grid/Grid.h>

#pragma once

#if not defined (ENABLE_ZMOBIUS) || not defined (ENABLE_FERMION_INSTANTIATIONS)
#include <iostream>

int main(void) {
  std::cout << "This build of Grid was configured to exclude ZMobius fermion instantiations, "
	    << "which this test relies on. "
	    << "Please reconfigure and rebuild Grid with --enable-zmobius --enable-fermion-instantiations "
	    << "to run this test."
	    << std::endl;
  return 1;
}
#endif
