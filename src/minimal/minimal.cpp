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

  // create a grid and a copy
  GRIDNODE *grid = new GRIDNODE[GRID_SIZE];
  GRIDNODE *c = new GRIDNODE[GRID_SIZE];

#pragma acc enter data create(c[ : GRID_SIZE], grid[ : GRID_SIZE])

  // initialize with 1
  for (std::size_t i = 0; i < GRID_SIZE; ++i) {
    for (std::size_t j = 0; j < MAX_VARS_PER_NODE; ++j) {
      grid[i].v[j] = 1.0;
    }
  }

  // set some random values
  for (std::size_t i = 0; i < GRID_SIZE; i++) {
    grid[i].v[iH] = 2.0;
    grid[i].v[iR4] = 5.0;
    grid[i].v[iTime] = grid[i].v[iH] * grid[i].v[iR4];
  }

#pragma acc update device(grid[ : GRID_SIZE])

  // do some random arithmetic operations

#pragma acc parallel loop present(grid, c)
  for (std::size_t i = 0; i < GRID_SIZE; i++) {
#pragma acc loop independent
    for (std::size_t j = 1; j < MAX_VARS_PER_NODE - 1; j++) {
      // some random arithmetic operations
      c[i].v[j] = grid->v[j - 1] * grid->v[j] / grid->v[j + 1];
    }
  }

#pragma acc exit data copyout(c[ : GRID_SIZE])

  // build checksum over grid
  double checksum = 0;
  for (std::size_t i = 0; i < GRID_SIZE; i++) {
    for (std::size_t j = 0; j < MAX_VARS_PER_NODE; j++) {
      checksum += c[i].v[j];
    }
  }

  std::cout << checksum << std::endl;

  delete[] c;
  delete[] grid;

  return 0;
}