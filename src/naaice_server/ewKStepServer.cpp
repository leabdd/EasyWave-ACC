#include <stdio.h>
#include <stdlib.h>

#include "utilits.h"
#include "cOgrd.h"
#include "easywave.h"

#include <unistd.h>
#include <stdint.h>
#include "naaice/naaice.h"
// #include "naaice/debug.h"
#include "naaice/naaice_swnaa.h"

#define CONNECTION_PORT 12345

#define Re 6384.e+3   // Earth radius
#define Gravity 9.81  // gravity acceleration

#define MAX_VARS_PER_NODE 9
#define iD 0
#define iH 1     // Height
#define iHmax 2  // Max height
#define iM 3     // Discharge flux in latitude (lambda)
#define iN 4     // Discharge flux in longitude (theta)
#define iR1 5
#define iR2 6
#define iR4 7
#define iTime 8

typedef double real;

struct GRIDNODE {
  real v[MAX_VARS_PER_NODE];
};

static int NLon, NLat;
static double LonMin, LonMax, LatMin, LatMax;
static double DLon, DLat;  // steps in grad
static double Dx, Dy;      // steps in m, dx must be multiplied by cos(y) before use
static struct GRIDNODE *Node;
static real *R6;  // cos(theta)
static real *C1;
static real *C2;
static real *C3;
static real *C4;
static int Imin;
static int Imax;
static int Jmin;
static int Jmax;

#define ind(j, i) ((i - 1) * NLat + j - 1)
#define getLon(i) (LonMin + (i - 1) * DLon)
#define getLat(j) (LatMin + (j - 1) * DLat)

#define nodL (nod - NLat)
#define nodR (nod + NLat)
#define nodD (nod - 1)
#define nodU (nod + 1)
#define nodRD (nod + NLat - 1)
#define nodLU (nod - NLat + 1)

#define vTime(i, j) Node[((i)-1) * NLat + (j)-1].v[iTime]

int ewKernel_Step(double mtime) {

  int i, j;
  real absH;
  struct GRIDNODE *nod;

#ifdef _OPENACC
  bool Imin_enlarge = false;
  bool Imax_enlarge = false;
  bool Jmin_enlarge = false;
  bool Jmax_enlarge = false;
#else
  int enlarge = 0;
#endif

  double local_clipThreshold = Par.sshClipThreshold;
  double local_arrivalThreshold = Par.sshArrivalThreshold;

  // sea floor topography (mass conservation)
  #pragma omp parallel for default(shared) private(i,j,nod,absH)
  // parallizes 2 Loops into 1 with collapse to gain performance
  #pragma acc parallel loop collapse(2) present(Node, R6, Imin, Imax, Jmin, Jmax)
  for (i = Imin; i <= Imax; i++) {
    for (j = Jmin; j <= Jmax; j++) {
      nod = &Node[ind(j, i)];

      if (nod->v[iD] < 0) continue;

      nod->v[iH] = nod->v[iH] - nod->v[iR1] * (nod->v[iM] - nodL->v[iM] +
                                                nod->v[iN] * R6[j] -
                                                nodD->v[iN] * R6[j - 1]);

      absH = fabs(nod->v[iH]);

      if (absH < local_clipThreshold) nod->v[iH] = 0.;

      if (nod->v[iH] > nod->v[iHmax]) nod->v[iHmax] = nod->v[iH];

      if (local_arrivalThreshold && nod->v[iTime] < 0 &&
          absH > local_arrivalThreshold)
        nod->v[iTime] = (real)mtime;
    }
  } 

  // open bondary conditions

  // async to gain speed because the loops dont affect each other
  if (Jmin <= 2) {
    #pragma acc parallel loop present(Node, C1) async
    for (i = 2; i <= (NLon - 1); i++) {
      nod = &Node[ind(1, i)];
      nod->v[iH] = sqrt(pow(nod->v[iN], 2.) +
                        0.25 * pow((nod->v[iM] + nodL->v[iM]), 2.)) *
                  C1[i];
      if (nod->v[iN] > 0) nod->v[iH] = -nod->v[iH];
    }
  }
  
  if (Imin <= 2) {
    #pragma acc parallel loop present(Node, C2) async
    for (j = 2; j <= (NLat - 1); j++) {
      nod = &Node[ind(j, 1)];
      nod->v[iH] = sqrt(pow(nod->v[iM], 2.) +
                        0.25 * pow((nod->v[iN] + nodD->v[iN]), 2.)) *
                  C2[j];
      if (nod->v[iM] > 0) nod->v[iH] = -nod->v[iH];
    }
  }

  if (Jmax >= (NLat - 1)) {
    #pragma acc parallel loop present(Node, C3) async
    for (i = 2; i <= (NLon - 1); i++) {
      nod = &Node[ind(NLat, i)];
      nod->v[iH] = sqrt(pow(nodD->v[iN], 2.) +
                        0.25 * pow((nod->v[iM] + nodD->v[iM]), 2.)) *
                  C3[i];
      if (nodD->v[iN] < 0) nod->v[iH] = -nod->v[iH];
    }
  }

  if (Imax >= (NLon - 1)) {
    #pragma acc parallel loop present(Node, C4) async
    for (j = 2; j <= (NLat - 1); j++) {
      nod = &Node[ind(j, NLon)];
      nod->v[iH] = sqrt(pow(nodL->v[iM], 2.) +
                        0.25 * pow((nod->v[iN] + nodD->v[iN]), 2.)) *
                  C4[j];
      if (nodL->v[iM] < 0) nod->v[iH] = -nod->v[iH];
    }
  }

  if (Jmin <= 2) {
    #pragma acc parallel present(Node, C1) async
    {
      nod = &Node[ind(1, 1)];
      nod->v[iH] = sqrt(pow(nod->v[iM], 2.) + pow(nod->v[iN], 2.)) * C1[1];
      if (nod->v[iN] > 0) nod->v[iH] = -nod->v[iH];
      nod = &Node[ind(1, NLon)];
      nod->v[iH] = sqrt(pow(nodL->v[iM], 2.) + pow(nod->v[iN], 2.)) * C1[NLon];
      if (nod->v[iN] > 0) nod->v[iH] = -nod->v[iH];
    }
  }

  if (Jmin >= (NLat - 1)) {
    #pragma acc parallel present(Node, C3) async
    {
      nod = &Node[ind(NLat, 1)];
      nod->v[iH] = sqrt(pow(nod->v[iM], 2.) + pow(nodD->v[iN], 2.)) * C3[1];
      if (nodD->v[iN] < 0) nod->v[iH] = -nod->v[iH];
      nod = &Node[ind(NLat, NLon)];
      nod->v[iH] = sqrt(pow(nodL->v[iM], 2.) + pow(nodD->v[iN], 2.)) * C3[NLon];
      if (nodD->v[iN] < 0) nod->v[iH] = -nod->v[iH];
    }
  }
  // wait to sync the async blocks for moment conservation
  #pragma acc wait

  // moment conservation
  #pragma omp parallel for default(shared) private(i,j,nod)
  // parallizes 2 Loops into 1 with collapse to gain performance
  #pragma acc parallel loop collapse(2) present(Node, Imin, Imax, Jmin, Jmax)
  for (i = Imin; i <= Imax; i++) {
    for (j = Jmin; j <= Jmax; j++) {
      nod = &Node[ind(j, i)];

      if (nod->v[iD] > 0 && nodR->v[iD] > 0) {
        nod->v[iM] = nod->v[iM] - nod->v[iR2] * (nodR->v[iH] - nod->v[iH]);
      }

      if (nod->v[iD] > 0 && nodU->v[iD] > 0) {
        nod->v[iN] = nod->v[iN] - nod->v[iR4] * (nodU->v[iH] - nod->v[iH]);
      }
    }
  } 

  // open boundaries

  // async to gain speed because the loops dont affect each other
  if (Jmin <= 2) { 
    #pragma acc parallel loop present(Node) async
    for (i = 1; i <= (NLon - 1); i++) {
      nod = &Node[ind(1, i)];
      nod->v[iM] = nod->v[iM] - nod->v[iR2] * (nodR->v[iH] - nod->v[iH]);
    }
  }

  if (Imin <= 2) {
    #pragma acc parallel loop present(Node) async 
    for (j = 1; j <= NLat; j++) {
      nod = &Node[ind(j, 1)];
      nod->v[iM] = nod->v[iM] - nod->v[iR2] * (nodR->v[iH] - nod->v[iH]);
    }
  }

  if (Jmax >= (NLat - 1)) {
    #pragma acc parallel loop present(Node) async 
    for (i = 1; i <= (NLon - 1); i++) {
      nod = &Node[ind(NLat, i)];
      nod->v[iM] = nod->v[iM] - nod->v[iR2] * (nodR->v[iH] - nod->v[iH]);
    }
  }

  if (Imin <= 2) {
    #pragma acc parallel loop present(Node) async 
    for (j = 1; j <= (NLat - 1); j++) {
      nod = &Node[ind(j, 1)];
      nod->v[iN] = nod->v[iN] - nod->v[iR4] * (nodU->v[iH] - nod->v[iH]);
    }
  }

  if (Jmin <= 2) {
    #pragma acc parallel loop present(Node) async
    for (i = 1; i <= NLon; i++) {
      nod = &Node[ind(1, i)];
      nod->v[iN] = nod->v[iN] - nod->v[iR4] * (nodU->v[iH] - nod->v[iH]);
    }
  }

  if (Imax >= (NLon - 1)) {
    #pragma acc parallel loop present(Node) async 
    for (j = 1; j <= (NLat - 1); j++) {
      nod = &Node[ind(j, NLon)];
      nod->v[iN] = nod->v[iN] - nod->v[iR4] * (nodU->v[iH] - nod->v[iH]);
    }
  }
  // wait to sync the async blocks for calculating area
  #pragma acc wait

  // calculation area for the next step

// a different version because OpenACC cant break out of parallel regions
// async to gain speed because the loops dont affect each other
#ifdef _OPENACC
  if (Imin > 2) {
    #pragma acc parallel loop present(Node) reduction(max : Imin_enlarge) async 
    for (j = Jmin; j <= Jmax; j++) {
      if (fabs(Node[ind(j, Imin + 2)].v[iH]) > local_clipThreshold) {
        Imin_enlarge = true;
      }
    }
  }

  if (Imax < (NLon - 1)) {
    #pragma acc parallel loop present(Node) reduction(max : Imax_enlarge) async 
    for (j = Jmin; j <= Jmax; j++) {
      if (fabs(Node[ind(j, Imax - 2)].v[iH]) > local_clipThreshold) {
        Imax_enlarge = true;
      }
    }
  }

  if (Jmin > 2) {
    #pragma acc parallel loop present(Node) reduction(max : Jmin_enlarge) async 
    for (i = Imin; i <= Imax; i++) {
      if (fabs(Node[ind(Jmin + 2, i)].v[iH]) > local_clipThreshold) {
          Jmin_enlarge = true;
      }
    }
  }

  if (Jmax < (NLat - 1)) {
    #pragma acc parallel loop present(Node) reduction(max : Jmax_enlarge) async 
    for (i = Imin; i <= Imax; i++) {
      if (fabs(Node[ind(Jmax - 2, i)].v[iH]) > local_clipThreshold) {
        Jmax_enlarge = true;
      }
      
    }
  }
  // wait to sync before enlarge
  #pragma acc wait

  if (Imin_enlarge) {
    Imin--;
    if (Imin < 2) Imin = 2;
    #pragma acc update device(Imin)
  }

  if (Imax_enlarge) {
    Imax++;
    if (Imax > (NLon - 1)) Imax = NLon - 1;
    #pragma acc update device(Imax)
  }

  if (Jmin_enlarge) {
    Jmin--;
    if (Jmin < 2) Jmin = 2;
    #pragma acc update device(Jmin)
  }

  if (Jmax_enlarge) {
    Jmax++;
    if (Jmax > (NLat - 1)) Jmax = NLat - 1;
    #pragma acc update device(Jmax)
  }

#else
  // OMP version can break in loops and so is much shorter
  if( Imin > 2 ) {
    for( enlarge=0, j=Jmin; j<=Jmax; j++ ) {
      if( fabs(Node[ind(j,Imin+2)].v[iH]) > Par.sshClipThreshold ) { enlarge = 1; break; }
    }
    if( enlarge ) { Imin--; if( Imin < 2 ) Imin = 2; }
  }
  if( Imax < (NLon-1) ) {
    for( enlarge=0, j=Jmin; j<=Jmax; j++ ) {
      if( fabs(Node[ind(j,Imax-2)].v[iH]) > Par.sshClipThreshold ) { enlarge = 1; break; }
    }
    if( enlarge ) { Imax++; if( Imax > (NLon-1) ) Imax = NLon-1; }
  }
  if( Jmin > 2 ) {
    for( enlarge=0, i=Imin; i<=Imax; i++ ) {
      if( fabs(Node[ind(Jmin+2,i)].v[iH]) > Par.sshClipThreshold ) { enlarge = 1; break; }
    }
    if( enlarge ) { Jmin--; if( Jmin < 2 ) Jmin = 2; }
  }
  if( Jmax < (NLat-1) ) {
    for( enlarge=0, i=Imin; i<=Imax; i++ ) {
      if( fabs(Node[ind(Jmax-2,i)].v[iH]) > Par.sshClipThreshold ) { enlarge = 1; break; }
    }
    if( enlarge ) { Jmax++; if( Jmax > (NLat-1) ) Jmax = NLat-1; }
  }
#endif
  return 0;
}

uint8_t do_procedure(struct naaice_communication_context *comm_ctx)
{
    printf("in do_procedure\n");

    
    struct EWPARAMS Par;
    double simtime;
    
    memcpy(&Node, comm_ctx->mr_local_data[0].addr, sizeof(struct GRIDNODE) * NLon * NLat);
    memcpy(&R6, comm_ctx->mr_local_data[1].addr, sizeof(real) * NLat + 1);
    memcpy(&C1, comm_ctx->mr_local_data[2].addr, sizeof(real) * NLon + 1);
    memcpy(&C2, comm_ctx->mr_local_data[3].addr, sizeof(real) * NLat + 1);
    memcpy(&C3, comm_ctx->mr_local_data[4].addr, sizeof(real) * NLon + 1);
    memcpy(&C4, comm_ctx->mr_local_data[5].addr, sizeof(real) * NLat + 1);
    memcpy(&Imin, comm_ctx->mr_local_data[6].addr, sizeof(int));
    memcpy(&Imax, comm_ctx->mr_local_data[7].addr, sizeof(int));
    memcpy(&Jmin, comm_ctx->mr_local_data[8].addr, sizeof(int));
    memcpy(&Jmax, comm_ctx->mr_local_data[9].addr, sizeof(int));
    memcpy(&NLon, comm_ctx->mr_local_data[10].addr, sizeof(int));
    memcpy(&NLat, comm_ctx->mr_local_data[11].addr, sizeof(int));
    memcpy(&Par, comm_ctx->mr_local_data[12].addr, sizeof(EWPARAMS));
    memcpy(&simtime, comm_ctx->mr_local_data[13].addr, sizeof(double));

    printf("in ewKernel_Step\n");
    ewKernel_Step(simtime);

    // Kann das auch auf [12] sein?
    memcpy(comm_ctx->mr_local_data[14].addr, &Par, sizeof(EWPARAMS));

    return 0;
}

int main(int argc, __attribute__((unused)) char *argv[])
{

    // Handle command line arguments.
    printf("-- Handling Command Line Arguments --\n");
    if (argc != 1)
    {
        fprintf(stderr,
                "Server should be called without arguments.\n");
        return -1;
    }

    // Communication context struct.
    // This will hold all information necessary for the connection.
    printf("-- Initializing Communication Context --\n");
    struct naaice_communication_context *comm_ctx = NULL;

    // Initialize the communication context struct.
    if (naaice_swnaa_init_communication_context(&comm_ctx, CONNECTION_PORT))
    {
        return -1;
    }

    // Now, handle connection setup.
    printf("-- Setting Up Connection --\n");
    if (naaice_swnaa_setup_connection(comm_ctx))
    {
        return -1;
    }

    // Receive MRSP message from the host.
    printf("-- Doing MRSP --\n");
    if (naaice_swnaa_do_mrsp(comm_ctx))
    {
        return -1;
    }

    // Specify input and output parameters.
    // TODO: Change to use the input_params and output_params.
    printf("-- Specifying Input and Output Memory Regions --\n");
    if (naaice_swnaa_set_input_mr(comm_ctx, 0))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 1))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 2))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 3))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 4))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 5))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 6))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 7))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 8))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 9))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 10))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 11))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 12))
    {
        return -1;
    }
    if (naaice_swnaa_set_input_mr(comm_ctx, 13))
    {
        return -1;
    }
      
    if (naaice_swnaa_set_output_mr(comm_ctx, 14))
    {
        return -1;
    }

    while (comm_ctx->state >= MRSP_DONE)
    {

        // Receive data transfer from host.
        printf("-- Receiving Data Transfer --\n");
        if (naaice_swnaa_receive_data_transfer(comm_ctx))
        {
            return -1;
        }
        if (comm_ctx->state < MRSP_DONE)
        {
            break;
        }

        // Now that all data has arrived, perform the RPC.
        printf("-- Doing RPC --\n");
        printf("Function Code: %d\n", comm_ctx->fncode);
        uint8_t errorcode = do_procedure(comm_ctx);

        // Finally, write back the results to the host.
        printf("-- Writing Back Data --\n");
        if (naaice_swnaa_do_data_transfer(comm_ctx, errorcode))
        {
            return -1;
        }

        if (naaice_swnaa_poll_and_handle_connection_event(comm_ctx))
        {
            return -1;
        }
    }

    // Disconnect and clean up.
    printf("-- Cleaning Up --\n");
    if (naaice_swnaa_disconnect_and_cleanup(comm_ctx))
    {
        return -1;
    }

    return 0;
}
