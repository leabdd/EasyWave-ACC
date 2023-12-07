#include <cstddef>
#include <iostream>

#define MAX_VARS_PER_NODE 9

struct GRIDNODE {
  double v[MAX_VARS_PER_NODE];
};

// this is my helper function to address the correct index using
// MAX_VARS_PER_NODE and the node index
#define val_at(node, var) (node * MAX_VARS_PER_NODE) + var

// instead if defines I use an enum, as it is less prone to errors as defined
// enumertions
enum { iD = 0, iH, iHmax, iM, iN, iR1, iR2, iR4, iTime };

int main(int argc, char **argv) {
  constexpr std::size_t GRID_SIZE = 10000000;

  // create a grid
  GRIDNODE *grid = new GRIDNODE[GRID_SIZE];

  // initialize with 1
  for (std::size_t i = 0; i < GRID_SIZE; ++i) {
    for (std::size_t j = 0; j < MAX_VARS_PER_NODE; ++j) {
      grid[i].v[j] = 1.0;
    }
  }

  // this is the size of the grid, in terms of the number of variables
  std::size_t cont_size = sizeof(GRIDNODE) / sizeof(double) * GRID_SIZE;

  // as we know that the GRIDNODE struct only consists of a double array and it
  // is allocated as 9 * GRID_SIZE * sizeof(double), we can safely cast a double
  // pointer to the start of the grid array
  double *my_pointer = reinterpret_cast<double *>(grid);

  // set some random values
  for (std::size_t i = 0; i < GRID_SIZE; i++) {
    my_pointer[val_at(i, iH)] = 2.0;
    my_pointer[val_at(i, iR4)] = 5.0;
    my_pointer[val_at(i, iTime)] =
        my_pointer[val_at(i, iH)] * my_pointer[val_at(i, iR4)];
  }

  // here we will store the results from the device
  double *c = new double[cont_size];

#pragma acc parallel loop copyin(my_pointer[ : cont_size])                     \
    copyout(c[ : cont_size])
  for (std::size_t i = 0; i < GRID_SIZE; i++) {
#pragma acc loop independent
    for (std::size_t j = 1; j < MAX_VARS_PER_NODE - 1; j++) {
      // some random arithmetic operations
      c[val_at(i, j)] = my_pointer[val_at(i, j - 1)] *
                        my_pointer[val_at(i, j)] / my_pointer[val_at(i, j + 1)];
    }
  }

  // build checksum over grid
  double checksum = 0;
  for (std::size_t i = 0; i < GRID_SIZE; i++) {
    for (std::size_t j = 0; j < MAX_VARS_PER_NODE; j++) {
      checksum += c[val_at(i, j)];
    }
  }

  std::cout << checksum << std::endl;

  delete[] c;
  delete[] grid;

  return 0;
}