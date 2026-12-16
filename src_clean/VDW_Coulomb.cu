#include <complex>
#include "VDW_Coulomb.cuh"
#include "maths.cuh"
#include "Ewald_Energy_Functions.h"
#include "TailCorrection_Energy_Functions.h"
#include "gpu_compat.h"
#include <omp.h>

#include "DNN_HostGuest_Energy_Functions.h"
//Widom energy-grid accumulators/writer + the shared voxel-center helper, for the one-shot scan generator at the end//
//of this file. Order-sensitive: write_data.h relies on the includer for Components/Boxsize (they arrive via         //
//VDW_Coulomb.cuh above), so it must stay at the END of the include block. All its functions are static inline.      //
#include "write_data.h"

inline void checkCUDAErrorVDW(const char *msg)
{
    cudaError_t err = cudaGetLastError();
    if( cudaSuccess != err)
    {
        printf("CUDA Error: %s: %s.\n", msg, cudaGetErrorString(err) );
        exit(EXIT_FAILURE);
    }
}

//Zhao's note: There were a few variants of the same Setup_threadblock function, some of them are slightly different//
//This might be a point where debugging is needed//
void Setup_threadblock(size_t arraysize, size_t& Nblock, size_t& Nthread)
{
  //Zhao's note: Default thread should always be 64, 128, 256, 512, ...
  // This is because we are using partial sums, if arraysize is smaller than defaultthread, we need to make sure that
  //while Nthread is dividing by 2, it does not generate ODD NUMBER (for example, 5/2 = 2, then element 5 will be ignored)//
  if(arraysize == 0)  return;
  Nthread = DEFAULTTHREAD;
  Nblock = arraysize/Nthread;
  if(arraysize % Nthread > 0) Nblock ++;
}

void VDWReal_Total_CPU(Boxsize Box, Atoms* Host_System, Atoms* System, ForceField FF, Components SystemComponents, MoveEnergy& E)
{
  fprintf(SystemComponents.OUTPUT, "****** Calculating VDW + Real Energy (CPU) ******\n");
  ///////////////////////////////////////////////////////
  //All variables passed here should be device pointers//
  ///////////////////////////////////////////////////////
  //Copy Adsorbate to host//
  for(size_t ijk=1; ijk < SystemComponents.NComponents.x; ijk++) //Skip the first one(framework)
  {
    //if(Host_System[ijk].Allocate_size != System[ijk].Allocate_size)
    //{
      // if the host allocate_size is different from the device, allocate more space on the host
      Host_System[ijk].pos       = (double3*) malloc(System[ijk].Allocate_size*sizeof(double3));
      Host_System[ijk].scale     = (double*)  malloc(System[ijk].Allocate_size*sizeof(double));
      Host_System[ijk].charge    = (double*)  malloc(System[ijk].Allocate_size*sizeof(double));
      Host_System[ijk].scaleCoul = (double*)  malloc(System[ijk].Allocate_size*sizeof(double));
      Host_System[ijk].Type      = (size_t*)  malloc(System[ijk].Allocate_size*sizeof(size_t));
      Host_System[ijk].MolID     = (size_t*)  malloc(System[ijk].Allocate_size*sizeof(size_t));
      Host_System[ijk].size      = System[ijk].size; 
      Host_System[ijk].Allocate_size = System[ijk].Allocate_size;
    //}
  
    //if(Host_System[ijk].Allocate_size = System[ijk].Allocate_size) //means there is no more space allocated on the device than host, otherwise, allocate more on host
    //{
      cudaMemcpy(Host_System[ijk].pos, System[ijk].pos, sizeof(double3)*System[ijk].Allocate_size, cudaMemcpyDeviceToHost);
      cudaMemcpy(Host_System[ijk].scale, System[ijk].scale, sizeof(double)*System[ijk].Allocate_size, cudaMemcpyDeviceToHost);
      cudaMemcpy(Host_System[ijk].charge, System[ijk].charge, sizeof(double)*System[ijk].Allocate_size, cudaMemcpyDeviceToHost);
      cudaMemcpy(Host_System[ijk].scaleCoul, System[ijk].scaleCoul, sizeof(double)*System[ijk].Allocate_size, cudaMemcpyDeviceToHost);
      cudaMemcpy(Host_System[ijk].Type, System[ijk].Type, sizeof(size_t)*System[ijk].Allocate_size, cudaMemcpyDeviceToHost);
      cudaMemcpy(Host_System[ijk].MolID, System[ijk].MolID, sizeof(size_t)*System[ijk].Allocate_size, cudaMemcpyDeviceToHost);
      Host_System[ijk].size = System[ijk].size;
      //printf("CPU CHECK: comp: %zu, Host Allocate_size: %zu, Allocate_size: %zu\n", ijk, Host_System[ijk].Allocate_size, System[ijk].Allocate_size);
    //}
  }
  //Write to a file for checking//
  std::ofstream textrestartFile{};
  std::string dirname="FirstBead/";
  std::string fname  = dirname + "/" + "Energy.data";
  std::filesystem::path cwd = std::filesystem::current_path();

  std::filesystem::path directoryName = cwd /dirname;
  std::filesystem::path fileName = cwd /fname;
  std::filesystem::create_directories(directoryName);

  textrestartFile = std::ofstream(fileName, std::ios::out);
  textrestartFile << "PosA PosB TypeA TypeB E" <<"\n";

  std::vector<double>Total_VDW  = {0.0, 0.0, 0.0};
  std::vector<double>Total_Real = {0.0, 0.0, 0.0};
  size_t count = 0; size_t cutoff_count=0;
  double VDW_energy   = 0.0; double Coul_energy = 0.0;
  //FOR DEBUGGING ENERGY//
  MoveEnergy FirstBeadE; MoveEnergy ChainE; size_t FBHGPairs=0; size_t FBGGPairs = 0;
                                            size_t CHGPairs=0;  size_t CGGPairs = 0;
  size_t selectedComp= 4;
  size_t selectedMol = 44;
  //size_t selectedMol = SystemComponents.NumberOfMolecule_for_Component[selectedComp] - 1;
  std::vector<double> FBES; std::vector<double> CHAINES;
  std::vector<double2> ComponentEnergy(SystemComponents.NComponents.x * SystemComponents.NComponents.x, {0.0, 0.0});
  int InteractionType;
  for(size_t compi=0; compi < SystemComponents.NComponents.x; compi++) 
  {
    const Atoms Component=Host_System[compi];
    for(size_t i=0; i<Component.size; i++)
    {
      //printf("comp: %zu, i: %zu, x: %.10f\n", compi, i, Component.pos[i].x);
      const double scaleA = Component.scale[i];
      const double chargeA = Component.charge[i];
      const double scalingCoulombA = Component.scaleCoul[i];
      const size_t typeA = Component.Type[i];
      const size_t MoleculeID = Component.MolID[i];
      for(size_t compj=0; compj < SystemComponents.NComponents.x; compj++)
      {
        //Determine Interaction type//
        if((compi < SystemComponents.NComponents.y) || (compj < SystemComponents.NComponents.y))
        {
          if(!(compi < SystemComponents.NComponents.y) || !(compj < SystemComponents.NComponents.y))
          {
            InteractionType = HG;
          }
          else
          {
            InteractionType = HH;
          }
        }
        else
        {
            InteractionType = GG;
        }

        const Atoms Componentj=Host_System[compj];
        for(size_t j=0; j<Componentj.size; j++)
          {
            const double scaleB = Componentj.scale[j];
            const double chargeB = Componentj.charge[j];
            const double scalingCoulombB = Componentj.scaleCoul[j];
            const size_t typeB = Componentj.Type[j];
            const size_t MoleculeIDB = Componentj.MolID[j];
            if(!((MoleculeID == MoleculeIDB) && (compi == compj)))
            {
              count++;
              double3 posvec = Component.pos[i] - Componentj.pos[j];
              PBC(posvec, Box.Cell, Box.InverseCell, Box.Cubic);
              const double rr_dot = dot(posvec, posvec);
              //printf("i: %zu, j: %zu, rr_dot: %.10f\n", i,j,rr_dot);
              //if((compi > 0) && (compj > 0)) printf("CHECK_DIST: Compi: %zu Mol[%zu], compj: %zu Mol[%zu], rr_dot: %.5f\n", compi, MoleculeID, compj, MoleculeIDB, rr_dot);
              double result[2] = {0.0, 0.0};
              if(rr_dot < FF.CutOffVDW)
              {
                cutoff_count++;
                const double scaling = scaleA * scaleB;
                const size_t row = typeA*FF.size+typeB;
                const double FFarg[5] = {FF.epsilon[row], FF.sigma[row], FF.z[row], FF.shift[row], FF.C10[row]};
                VDW(FFarg, rr_dot, scaling, result, FF.Use1264);
                Total_VDW[InteractionType] += 0.5*result[0];
                //if((compi > 0) && (compj > 0)) printf("Compi: %zu Mol[%zu], compj: %zu Mol[%zu], GG_E: %.5f\n", compi, MoleculeID, compj, MoleculeIDB, result[0]);
                VDW_energy   += 0.5*result[0];
                ComponentEnergy[compi * SystemComponents.NComponents.x + compj].x += 0.5*result[0];
                //if(std::abs(result[0]) > 10000) printf("Very High Energy (VDW), comps: %zu, %zu, MolID: %zu %zu, Atom: %zu %zu, E: %.5f\n", compi, compj, MoleculeID, MoleculeIDB, i, j, result[0]);
                //DEBUG//
                if(MoleculeID == selectedMol && (compi == selectedComp)) 
                {
                  if(i%Component.Molsize == 0)//First Bead//
                  {
                    if(compj == 0){FirstBeadE.HGVDW += result[0]; FBHGPairs ++;}
                    else
                    {
                      //printf("FB_GG: posi: %zu, typeA: %zu, comp: %zu, ENERGY: %.5f\n", j, typeB, compj, result[0]);
                      FirstBeadE.GGVDW += result[0]; FBGGPairs ++;
                    }
                  }
                  else
                  { if(compj == 0){ChainE.HGVDW += result[0]; CHGPairs ++;}
                    else
                    {
                      //printf("Chain_GG: posi: %zu, typeA: %zu, comp: %zu, ENERGY: %.5f\n", j, typeB, compj, result[0]);
                      ChainE.GGVDW += result[0]; CGGPairs ++;
                    } 
                  }
                }
              }
              if (!FF.noCharges && rr_dot < FF.CutOffCoul)
              {
                const double r = sqrt(rr_dot);
                const double scalingCoul = scalingCoulombA * scalingCoulombB;
                double resultCoul[2] = {0.0, 0.0};
                CoulombReal(chargeA, chargeB, r, scalingCoul, resultCoul, Box.Prefactor, Box.Alpha);
                Total_Real[InteractionType] += 0.5*resultCoul[0];
                Coul_energy  += 0.5*resultCoul[0];
                ComponentEnergy[compi * SystemComponents.NComponents.x + compj].y += 0.5*resultCoul[0];
                //if(std::abs(result[0]) > 10000) printf("Very High Energy (Coul), comps: %zu, %zu, MolID: %zu %zu, Atom: %zu %zu, E: %.5f\n", compi, compj, MoleculeID, MoleculeIDB, i, j, resultCoul[0]);
                //DEBUG//
                if(MoleculeID == selectedMol && (compi == selectedComp))
                {
                  if(i%Component.Molsize == 0)//First Bead//
                  {
                    if(compj == 0){FirstBeadE.HGReal += resultCoul[0]; FBHGPairs ++;}
                    else
                    {
                      FirstBeadE.GGReal += resultCoul[0]; FBGGPairs ++;
                    }
                  }
                  else
                  { if(compj == 0){ChainE.HGReal += resultCoul[0]; CHGPairs ++;}
                    else{ChainE.GGReal += resultCoul[0]; CGGPairs ++;}
                  }
                }
              }
            }
          }
      }
    }  
  }
  //printf("%zu interactions, within cutoff: %zu, energy: %.10f\n", count, Total_energy, cutoff_count);
  fprintf(SystemComponents.OUTPUT, "Host-Host   VDW: %.5f; Real: %.5f\n", Total_VDW[HH], Total_Real[HH]);
  fprintf(SystemComponents.OUTPUT, "Host-Guest  VDW: %.5f; Real: %.5f\n", Total_VDW[HG], Total_Real[HG]);
  fprintf(SystemComponents.OUTPUT, "Guest-Guest VDW: %.5f; Real: %.5f\n", Total_VDW[GG], Total_Real[GG]);

  E.HHVDW = Total_VDW[HH]; E.HHReal= Total_Real[HH];
  E.HGVDW = Total_VDW[HG]; E.HGReal= Total_Real[HG];
  E.GGVDW = Total_VDW[GG]; E.GGReal= Total_Real[GG];

  fprintf(SystemComponents.OUTPUT, "********** PRINTING COMPONENT ENERGIES**********\n");
  for(size_t i = 0; i < SystemComponents.NComponents.x; i++)
    for(size_t j = i; j < SystemComponents.NComponents.x; j++)
    {
      double VDW = (i == j) ? ComponentEnergy[i * SystemComponents.NComponents.x + j].x : 2.0 * ComponentEnergy[i * SystemComponents.NComponents.x + j].x;
      double Real = (i == j) ? ComponentEnergy[i * SystemComponents.NComponents.x + j].y : 2.0 * ComponentEnergy[i * SystemComponents.NComponents.x + j].y;
      fprintf(SystemComponents.OUTPUT, "Compoent [%zu-%zu], VDW: %.5f, Real: %.5f\n", i, j, VDW, Real);
      
    }
  textrestartFile.close();
}

////////////////////////////// GPU CODE //////////////////////////

__global__ void one_thread_GPU_test(Boxsize Box, Atoms* System, ForceField FF, double* xxx)
{
  bool DEBUG=false;
  //Zhao's note: added temp_xxx values for checking individual energy for each molecule//
  double temp_energy = 0.0; double temp_firstbead = 0.0; double temp_chain = 0.0; int temp_count = -1;
  double Total_energy = 0.0; size_t count = 0; size_t cutoff_count=0;
  double VDW_energy = 0.0; double Coul_energy = 0.0;
  for(size_t compi=0; compi < 2; compi++) //Zhao's note: hard coded component, change
  {
    const Atoms Component=System[compi];
    //printf("GPU CHECK: Comp: %lu, Comp size: %lu, Allocate size: %lu\n", compi, Component.size, Component.Allocate_size);
    for(size_t i=0; i<Component.size; i++)
    {
      //printf("comp: %lu, i: %lu, x: %.10f\n", compi, i, Component.pos[i].x);
      const double scaleA = Component.scale[i];
      const double chargeA = Component.charge[i];
      const double scalingCoulombA = Component.scaleCoul[i];
      const size_t typeA = Component.Type[i];
      const size_t MoleculeID = Component.MolID[i];
      if(DEBUG){if(MoleculeID == 5) temp_count++;} //For testing individual molecule energy//
      for(size_t compj=0; compj < 2; compj++) //Zhao's note: hard coded component, change
      {
        if(!((compi == 0) && (compj == 0))) //ignore fraemwrok-framework interaction
        {
          const Atoms Componentj=System[compj];
          for(size_t j=0; j<Componentj.size; j++)
          {
            const double scaleB = Componentj.scale[j];
            const double chargeB = Componentj.charge[j];
            const double scalingCoulombB = Componentj.scaleCoul[j];
            const size_t typeB = Componentj.Type[j];
            const size_t MoleculeIDB = Componentj.MolID[j];
            if(!((MoleculeID == MoleculeIDB) &&(compi == compj)))
            {
              count++;
              double3 posvec = Component.pos[i] - Componentj.pos[j];
              PBC(posvec, Box.Cell, Box.InverseCell, Box.Cubic);

              const double rr_dot = dot(posvec, posvec);
              double result[2] = {0.0, 0.0};
              if(rr_dot < FF.CutOffVDW)
              {
                cutoff_count++;
                const double scaling = scaleA * scaleB;
                const size_t row = typeA*FF.size+typeB;
                const double FFarg[5] = {FF.epsilon[row], FF.sigma[row], FF.z[row], FF.shift[row], FF.C10[row]};
                VDW(FFarg, rr_dot, scaling, result, FF.Use1264);
                Total_energy += 0.5*result[0];
                VDW_energy   += 0.5*result[0];
                if(DEBUG){if(MoleculeID == 5)
                { 
                  temp_energy += result[0];
                  if(temp_count == 0){temp_firstbead += result[0];}
                  else {temp_chain += result[0];}
                } 
              }}
              //  printf("SPECIEL CHECK: compi: %lu, i: %lu, compj: %lu, j: %lu, pos: %.5f, %.5f, %.5f, rr_dot: %.10f, energy: %.10f\n", compi,i,compj,j,Component.pos[i].x, Component.pos[i].y, Component.pos[i].z, rr_dot, result[0]);
              if (!FF.noCharges && rr_dot < FF.CutOffCoul)
              {
                const double r = sqrt(rr_dot);
                const double scalingCoul = scalingCoulombA * scalingCoulombB;
                double resultCoul[2] = {0.0, 0.0};
                CoulombReal(chargeA, chargeB, r, scalingCoul, resultCoul, Box.Prefactor, Box.Alpha);
                Total_energy += 0.5*resultCoul[0]; //prefactor merged in the CoulombReal function
                Coul_energy  += 0.5*resultCoul[0];
              }
            }
          }
        }
      }
    }
  }
  if(DEBUG) printf("For Molecule 5, energy: %.10f, firstbead: %.10f, chain: %.10f\n", temp_energy, temp_firstbead, temp_chain);
  xxx[0] = Total_energy;
  printf("GPU (one Thread) Total Energy: %.5f, VDW Energy: %.5f, Coulomb Energy: %.5f\n", Total_energy, VDW_energy, Coul_energy);
  //printf("xxx: %.10f\n", Total_energy);
}
/*
__device__ __forceinline__ 
double fast_float2double (float a)
{
    unsigned int ia = __float_as_int (a);
    return __hiloint2double ((((ia >> 3) ^ ia) & 0x07ffffff) ^ ia, ia << 29);
}
*/

double CPU_EwaldDifference(Boxsize& Box, Atoms& New, Atoms& Old, ForceField& FF, Components& SystemComponents, size_t SelectedComponent, bool Swap, size_t SelectedTrial)
{
  int kx_max = Box.kmax.x;
  int ky_max = Box.kmax.y;
  int kz_max = Box.kmax.z;
  if(FF.noCharges) return 0.0;
  double alpha = Box.Alpha; double alpha_squared = alpha * alpha;
  double prefactor = Box.Prefactor * (2.0 * M_PI / Box.Volume);

  double ewaldE = 0.0;

  Boxsize Host_Box;
  Host_Box.Cell        = (double*) malloc(9 * sizeof(double)); cudaMemcpy(Host_Box.Cell, Box.Cell, 9*sizeof(double), cudaMemcpyDeviceToHost);
  Host_Box.InverseCell = (double*) malloc(9 * sizeof(double)); cudaMemcpy(Host_Box.InverseCell, Box.InverseCell, 9*sizeof(double), cudaMemcpyDeviceToHost);
  Host_Box.Cubic       = Box.Cubic;

  double ax[3] = {Host_Box.InverseCell[0], Host_Box.InverseCell[3], Host_Box.InverseCell[6]}; //printf("ax: %.10f, %.10f, %.10f\n", Box.InverseCell[0], Box.InverseCell[3], Box.InverseCell[6]);
  double ay[3] = {Host_Box.InverseCell[1], Host_Box.InverseCell[4], Host_Box.InverseCell[7]}; //printf("ay: %.10f, %.10f, %.10f\n", Box.InverseCell[1], Box.InverseCell[4], Box.InverseCell[7]);
  double az[3] = {Host_Box.InverseCell[2], Host_Box.InverseCell[5], Host_Box.InverseCell[8]}; //printf("az: %.10f, %.10f, %.10f\n", Box.InverseCell[2], Box.InverseCell[5], Box.InverseCell[8]);

  size_t Oldsize = 0; size_t Newsize = SystemComponents.Moleculesize[SelectedComponent];

  size_t numberOfAtoms = SystemComponents.Moleculesize[SelectedComponent];
  //Zhao's note: translation/rotation/reinsertion involves new + old states. Insertion/Deletion only has the new state.
  if(!Swap)
  {
    numberOfAtoms  += SystemComponents.Moleculesize[SelectedComponent];
    Oldsize         = SystemComponents.Moleculesize[SelectedComponent];
  }
  //std::vector<std::complex<double>>eik_x(numberOfAtoms * (kx_max + 1));
  //std::vector<std::complex<double>>eik_y(numberOfAtoms * (ky_max + 1));
  //std::vector<std::complex<double>>eik_z(numberOfAtoms * (kz_max + 1));
  //std::vector<std::complex<double>>eik_xy(numberOfAtoms);
  //std::vector<std::complex<double>>tempEik(SystemComponents.AdsorbateEik.size());
  size_t numberOfWaveVectors = (kx_max + 1) * (2 * ky_max + 1) * (2 * kz_max + 1);
  SystemComponents.tempEik.resize(numberOfWaveVectors);
  //Create Temporary Struct for storing values//
  Atoms TempAtoms;
  TempAtoms.pos       = (double3*) malloc(numberOfAtoms * sizeof(double3));
  TempAtoms.scale     = (double*)  malloc(numberOfAtoms * sizeof(double));
  TempAtoms.charge    = (double*)  malloc(numberOfAtoms * sizeof(double));
  TempAtoms.scaleCoul = (double*)  malloc(numberOfAtoms * sizeof(double));
  TempAtoms.Type      = (size_t*)  malloc(numberOfAtoms * sizeof(size_t));
  TempAtoms.MolID     = (size_t*)  malloc(numberOfAtoms * sizeof(size_t));
  if(Swap)
  {
    //Copy the NEW values, first bead first, First bead stored in Old, at the first element//
    cudaMemcpy(TempAtoms.pos,       Old.pos,       sizeof(double3), cudaMemcpyDeviceToHost);
    cudaMemcpy(TempAtoms.scale,     Old.scale,     sizeof(double),  cudaMemcpyDeviceToHost);
    cudaMemcpy(TempAtoms.charge,    Old.charge,    sizeof(double),  cudaMemcpyDeviceToHost);
    cudaMemcpy(TempAtoms.scaleCoul, Old.scaleCoul, sizeof(double),  cudaMemcpyDeviceToHost);
    cudaMemcpy(TempAtoms.Type,      Old.Type,      sizeof(size_t),  cudaMemcpyDeviceToHost);
    cudaMemcpy(TempAtoms.MolID,     Old.MolID,     sizeof(size_t),  cudaMemcpyDeviceToHost);
    //Copy the NEW Orientation for the selected Trial, stored in New//
    size_t chainsize  = SystemComponents.Moleculesize[SelectedComponent] - 1;
    size_t selectsize = chainsize * SelectedTrial;
    cudaMemcpy(&TempAtoms.pos[1],       &New.pos[selectsize],       chainsize * sizeof(double3),cudaMemcpyDeviceToHost);
    cudaMemcpy(&TempAtoms.scale[1],     &New.scale[selectsize],     chainsize * sizeof(double), cudaMemcpyDeviceToHost);
    cudaMemcpy(&TempAtoms.charge[1],    &New.charge[selectsize],    chainsize * sizeof(double), cudaMemcpyDeviceToHost);
    cudaMemcpy(&TempAtoms.scaleCoul[1], &New.scaleCoul[selectsize], chainsize * sizeof(double), cudaMemcpyDeviceToHost);
    cudaMemcpy(&TempAtoms.Type[1],      &New.Type[selectsize],      chainsize * sizeof(size_t), cudaMemcpyDeviceToHost);
    cudaMemcpy(&TempAtoms.MolID[1],     &New.MolID[selectsize],     chainsize * sizeof(size_t), cudaMemcpyDeviceToHost);
  }
  else //Translation/Rotation//
  {
    cudaMemcpy(TempAtoms.pos,       Old.pos,       Oldsize * sizeof(double3), cudaMemcpyDeviceToHost);
    cudaMemcpy(TempAtoms.scale,     Old.scale,     Oldsize * sizeof(double),  cudaMemcpyDeviceToHost);
    cudaMemcpy(TempAtoms.charge,    Old.charge,    Oldsize * sizeof(double),  cudaMemcpyDeviceToHost);
    cudaMemcpy(TempAtoms.scaleCoul, Old.scaleCoul, Oldsize * sizeof(double),  cudaMemcpyDeviceToHost);
    cudaMemcpy(TempAtoms.Type,      Old.Type,      Oldsize * sizeof(size_t),  cudaMemcpyDeviceToHost);
    cudaMemcpy(TempAtoms.MolID,     Old.MolID,     Oldsize * sizeof(size_t),  cudaMemcpyDeviceToHost);

    cudaMemcpy(&TempAtoms.pos[Oldsize],       New.pos,       Newsize * sizeof(double3), cudaMemcpyDeviceToHost);
    cudaMemcpy(&TempAtoms.scale[Oldsize],     New.scale,     Newsize * sizeof(double), cudaMemcpyDeviceToHost);
    cudaMemcpy(&TempAtoms.charge[Oldsize],    New.charge,    Newsize * sizeof(double), cudaMemcpyDeviceToHost);
    cudaMemcpy(&TempAtoms.scaleCoul[Oldsize], New.scaleCoul, Newsize * sizeof(double), cudaMemcpyDeviceToHost);
    cudaMemcpy(&TempAtoms.Type[Oldsize],      New.Type,      Newsize * sizeof(size_t), cudaMemcpyDeviceToHost);
    cudaMemcpy(&TempAtoms.MolID[Oldsize],     New.MolID,     Newsize * sizeof(size_t), cudaMemcpyDeviceToHost);
  }
  for(size_t i=0; i < numberOfAtoms; i++) fprintf(SystemComponents.OUTPUT, "TempAtoms: %.5f %.5f %.5f\n", TempAtoms.pos[i].x, TempAtoms.pos[i].y, TempAtoms.pos[i].z);
  double start = omp_get_wtime();  
  // Construct exp(ik.r) for atoms and k-vectors kx, ky, kz = 0, 1 explicitly
  size_t count=0;
  //Old//
  for(size_t posi=0; posi < Oldsize; ++posi)
  {
    //determine the component for i
    double3 pos = TempAtoms.pos[posi];
    SystemComponents.eik_x[posi + 0 * numberOfAtoms] = std::complex<double>(1.0, 0.0);
    SystemComponents.eik_y[posi + 0 * numberOfAtoms] = std::complex<double>(1.0, 0.0);
    SystemComponents.eik_z[posi + 0 * numberOfAtoms] = std::complex<double>(1.0, 0.0);
    double3 s; matrix_multiply_by_vector(Host_Box.InverseCell, pos, s); s*=2*M_PI;
    SystemComponents.eik_x[posi + 1 * numberOfAtoms] = std::complex<double>(std::cos(s.x), std::sin(s.x));
    SystemComponents.eik_y[posi + 1 * numberOfAtoms] = std::complex<double>(std::cos(s.y), std::sin(s.y));
    SystemComponents.eik_z[posi + 1 * numberOfAtoms] = std::complex<double>(std::cos(s.z), std::sin(s.z));
    count++; 
  }
  //New//
  for(size_t posi=Oldsize; posi < Oldsize + Newsize; ++posi)
  {
    //determine the component for i
    double3 pos = TempAtoms.pos[posi];
    SystemComponents.eik_x[posi + 0 * numberOfAtoms] = std::complex<double>(1.0, 0.0);
    SystemComponents.eik_y[posi + 0 * numberOfAtoms] = std::complex<double>(1.0, 0.0);
    SystemComponents.eik_z[posi + 0 * numberOfAtoms] = std::complex<double>(1.0, 0.0);
    double3 s; matrix_multiply_by_vector(Host_Box.InverseCell, pos, s); s*=2*M_PI;
    SystemComponents.eik_x[posi + 1 * numberOfAtoms] = std::complex<double>(std::cos(s.x), std::sin(s.x));
    SystemComponents.eik_y[posi + 1 * numberOfAtoms] = std::complex<double>(std::cos(s.y), std::sin(s.y));
    SystemComponents.eik_z[posi + 1 * numberOfAtoms] = std::complex<double>(std::cos(s.z), std::sin(s.z));
    count++;
  }
  // Calculate remaining positive kx, ky and kz by recurrence
  for(size_t kx = 2; kx <= kx_max; ++kx)
  {
    for(size_t i = 0; i != numberOfAtoms; ++i)
    {
      SystemComponents.eik_x[i + kx * numberOfAtoms] = SystemComponents.eik_x[i + (kx - 1) * numberOfAtoms] * SystemComponents.eik_x[i + 1 * numberOfAtoms];
    }
  }
  for(size_t ky = 2; ky <= ky_max; ++ky)
  {
    for(size_t i = 0; i != numberOfAtoms; ++i)
    {
      SystemComponents.eik_y[i + ky * numberOfAtoms] = SystemComponents.eik_y[i + (ky - 1) * numberOfAtoms] * SystemComponents.eik_y[i + 1 * numberOfAtoms];
    }
  }
  for(size_t kz = 2; kz <= kz_max; ++kz)
  {
    for(size_t i = 0; i != numberOfAtoms; ++i)
    {
      SystemComponents.eik_z[i + kz * numberOfAtoms] = SystemComponents.eik_z[i + (kz - 1) * numberOfAtoms] * SystemComponents.eik_z[i + 1 * numberOfAtoms];
    }
  }
 
  size_t nvec = 0;
  std::complex<double> cksum_old(0.0, 0.0);
  std::complex<double> cksum_new(0.0, 0.0);
  //for debugging
  for(std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    double kvec_x[3]; for(size_t j = 0; j < 3; j++) kvec_x[j] = 2.0 * M_PI * static_cast<double>(kx) * ax[j];
    // Only positive kx are used, the negative kx are taken into account by the factor of two
    double factor = (kx == 0) ? (1.0 * prefactor) : (2.0 * prefactor);

    for(std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      double kvec_y[3]; for(size_t j = 0; j < 3; j++) kvec_y[j] = 2.0 * M_PI * static_cast<double>(ky) * ay[j];
      // Precompute and store eik_x * eik_y outside the kz-loop
      // OLD //
      for(size_t i = 0; i != numberOfAtoms; ++i)
      {
        std::complex<double> eiky_temp = SystemComponents.eik_y[i + numberOfAtoms * static_cast<size_t>(std::abs(ky))];
        eiky_temp.imag(ky>=0 ? eiky_temp.imag() : -eiky_temp.imag());
        SystemComponents.eik_xy[i] = SystemComponents.eik_x[i + numberOfAtoms * static_cast<size_t>(kx)] * eiky_temp;
      }

      for(std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        // Ommit kvec==0
        double ksqr = static_cast<double>(kx * kx + ky * ky + kz * kz);
        if(Box.UseLAMMPSEwald) //Overwrite ksqr if we use the LAMMPS Setup for Ewald//
        {
          const double lx = Box.Cell[0];
          const double ly = Box.Cell[4];
          const double lz = Box.Cell[8];
          const double xy = Box.Cell[3];
          const double xz = Box.Cell[6];
          const double yz = Box.Cell[7];
          const double ux = 2*M_PI/lx;
          const double uy = 2*M_PI*(-xy)/lx/ly;
          const double uz = 2*M_PI*(xy*yz - ly*xz)/lx/ly/lz;
          const double vy = 2*M_PI/ly;
          const double vz = 2*M_PI*(-yz)/ly/lz;
          const double wz = 2*M_PI/lz;
          const double kvecx = kx*ux;
          const double kvecy = kx*uy + ky*vy;
          const double kvecz = kx*uz + ky*vz + kz*wz;
          ksqr  = kvecx*kvecx + kvecy*kvecy + kvecz*kvecz;
        }
        if((ksqr > 1e-10) && (ksqr < Box.ReciprocalCutOff))
        {
          double kvec_z[3]; for(size_t j = 0; j < 3; j++) kvec_z[j] = 2.0 * M_PI * static_cast<double>(kz) * az[j];
          cksum_old = std::complex<double>(0.0, 0.0); cksum_new = std::complex<double>(0.0, 0.0);
          count=0;
          //OLD//
          for(size_t posi=0; posi<Oldsize; ++posi)
          {
            std::complex<double> eikz_temp = SystemComponents.eik_z[posi + numberOfAtoms * static_cast<size_t>(std::abs(kz))];
            eikz_temp.imag(kz>=0 ? eikz_temp.imag() : -eikz_temp.imag());
            double charge  = TempAtoms.charge[posi];
            double scaling = TempAtoms.scaleCoul[posi];
            cksum_old     += scaling * charge * (SystemComponents.eik_xy[posi] * eikz_temp);
            count++;
          }
          //NEW//
          for(size_t posi=Oldsize; posi<Oldsize + Newsize; ++posi)
          {
            std::complex<double> eikz_temp = SystemComponents.eik_z[posi + numberOfAtoms * static_cast<size_t>(std::abs(kz))];
            eikz_temp.imag(kz>=0 ? eikz_temp.imag() : -eikz_temp.imag());
            double charge  = TempAtoms.charge[posi];
            double scaling = TempAtoms.scaleCoul[posi];
            cksum_new     += scaling * charge * (SystemComponents.eik_xy[posi] * eikz_temp);
            count++;
          }
          //double rksq = (kvec_x + kvec_y + kvec_z).length_squared();
          double tempkvec[3] = {kvec_x[0]+kvec_y[0]+kvec_z[0], kvec_x[1]+kvec_y[1]+kvec_z[1], kvec_x[2]+kvec_y[2]+kvec_z[2]};
          double rksq = tempkvec[0]*tempkvec[0] + tempkvec[1]*tempkvec[1] + tempkvec[2]*tempkvec[2];
          double temp = factor * std::exp((-0.25 / alpha_squared) * rksq) / rksq;
          //std::complex<double> cksum_sub = SystemComponents.AdsorbateEik[nvec];
          //std::complex<double> cksum_add = SystemComponents.AdsorbateEik[nvec] + cksum_new - cksum_old;
          //double tempsum_add = temp * (cksum_add.real() * cksum_add.real() + cksum_add.imag() * cksum_add.imag());
          //double tempsum_sub = temp * (cksum_sub.real() * cksum_sub.real() + cksum_sub.imag() * cksum_sub.imag());
          //ewaldE += tempsum_add;
          //ewaldE -= tempsum_sub;
          //std::complex<double> cksum_add = SystemComponents.AdsorbateEik[nvec] + cksum_new - cksum_old;
          //std::complex<double> cksum = cksum_new - cksum_old;
          //double tempE;
          //tempE  += temp * std::norm(SystemComponents.AdsorbateEik[nvec] + cksum_new - cksum_old);
          //tempE  -= temp * std::norm(SystemComponents.AdsorbateEik[nvec]);
          ewaldE += temp * std::norm(SystemComponents.AdsorbateEik[nvec] + cksum_new - cksum_old);
          ewaldE -= temp * std::norm(SystemComponents.AdsorbateEik[nvec]);
          //ewaldE += tempE;
          SystemComponents.tempEik[nvec] = SystemComponents.AdsorbateEik[nvec] + cksum_new - cksum_old;
          //++nvec;
          //printf("GPU kx/ky/kz: %d %d %d temp: %.5f, tempE: %.5f\n", kx, ky, kz, temp, tempE);
          //printf("CPU kx/ky/kz: %d %d %d, new Vector: %.5f %.5f, cksum: %.5f %.5f, stored: %.5f %.5f\n", kx, ky, kz, cksum_add.real(), cksum_add.imag(), cksum.real(), cksum.imag(), SystemComponents.AdsorbateEik[nvec].real(), SystemComponents.AdsorbateEik[nvec].imag());
          //printf("CPU kx/ky/kz: %d %d %d, new Vector: %.5f %.5f, cknew: %.5f %.5f, ckold: %.5f %.5f\n", kx, ky, kz, cksum_add.real(), cksum_add.imag(), cksum_new.real(), cksum_new.imag(), cksum_old.real(), cksum_old.imag());
        } 
        ++nvec;
      }
    }
  }

  double end = omp_get_wtime();
  fprintf(SystemComponents.OUTPUT, "CPU Fourier took: %.12f sec, Post-Fourier (CPU) energy is %.5f\n", end - start, ewaldE);

  ///////////////////////////////
  // Subtract exclusion-energy // Zhao's note: taking out the pairs of energies that belong to the same molecule
  ///////////////////////////////
  double SelfEOld = 0.0; double SelfENew = 0.0;
  count=0;
  //OLD//
  for(size_t posi=0; posi<Oldsize; posi++)
  {
    double  charge  = TempAtoms.charge[posi];
    double  scaling = TempAtoms.scaleCoul[posi];
    double  factorA = charge * scaling;
    double3 posA = TempAtoms.pos[posi];
    for(size_t posj=posi+1; posj < Oldsize; posj++)
    {
      double  charge  = TempAtoms.charge[posj];
      double  scaling = TempAtoms.scaleCoul[posj];
      double  factorB = charge * scaling;
      double3 posB = TempAtoms.pos[posj];
      double3 posvec = posA - posB;
      PBC(posvec, Host_Box.Cell, Host_Box.InverseCell, Host_Box.Cubic);
      //double rr_dot = posvec[0]*posvec[0] + posvec[1]*posvec[1] + posvec[2]*posvec[2];
      double rr_dot = dot(posvec, posvec);
      double r = std::sqrt(rr_dot);
      SelfEOld      += Box.Prefactor * factorA * factorB * std::erf(alpha * r) / r;
    }
  }
  //NEW//
  for(size_t posi=Oldsize; posi!=Oldsize + Newsize; posi++)
  {
    double  charge  = TempAtoms.charge[posi];
    double  scaling = TempAtoms.scaleCoul[posi];
    double  factorA = charge * scaling;
    double3 posA = TempAtoms.pos[posi];
    for(size_t posj=posi+1; posj != Oldsize + Newsize; posj++)
    {
      double charge  = TempAtoms.charge[posj];
      double scaling = TempAtoms.scaleCoul[posj];
      double factorB = charge * scaling;
      double3 posB = TempAtoms.pos[posj];
      double3 posvec = posA - posB;
      PBC(posvec, Host_Box.Cell, Host_Box.InverseCell, Host_Box.Cubic);
      double rr_dot = dot(posvec, posvec);
      double r = std::sqrt(rr_dot);
      SelfENew      += Box.Prefactor * factorA * factorB * std::erf(alpha * r) / r;
    }
  }
  ewaldE -= SelfENew - SelfEOld;

  //////////////////////////
  // Subtract self-energy //
  //////////////////////////
  double prefactor_self = Box.Prefactor * alpha / std::sqrt(M_PI);
  double SelfExcludeOld = 0.0; double SelfExcludeNew = 0.0;
  //OLD//
  for(size_t i = 0; i != Oldsize; ++i)
  {
    double charge   = TempAtoms.charge[i];
    double scale    = TempAtoms.scale[i];
    SelfExcludeOld += prefactor_self * charge * charge * scale * scale;
  }
  //NEW//
  size_t j_count = 0;
  for(size_t i = Oldsize; i != Oldsize + Newsize; ++i)
  {
    double charge   = TempAtoms.charge[i];
    double scale    = TempAtoms.scale[i];
    SelfExcludeNew += prefactor_self * charge * charge * scale * scale;
    j_count++;
  }
  ewaldE -= SelfExcludeNew - SelfExcludeOld;

  return ewaldE;
}

__global__ void Calculate_Single_Body_Energy_VDWReal(Boxsize Box, Atoms* System, Atoms Old, Atoms New, ForceField FF, double* BlockEnergy, size_t ComponentID, size_t totalAtoms, size_t chainsize, bool* flag, int3 Nblocks, bool Do_New, bool Do_Old, int3 NComps)
{
  //divide species into Host-Host, Host-Guest, and Guest-Guest//
  //However, Host-Host and Guest-Guest are mutually exclusive//
  //If Host-Host, then there is no Guest-Guest//
  ///////////////////////////////////////////////////////
  //All variables passed here should be device pointers//
  ///////////////////////////////////////////////////////
  extern __shared__ double sdata[];
  int cache_id = threadIdx.x;
  size_t total_ij = blockIdx.x * blockDim.x + threadIdx.x;

  size_t HH_Nblock = static_cast<size_t>(Nblocks.x);
  size_t HG_Nblock = static_cast<size_t>(Nblocks.y);
  size_t GG_Nblock = static_cast<size_t>(Nblocks.z);
  size_t Total_Nblock = HH_Nblock + HG_Nblock + GG_Nblock; 

  //if(total_ij == 0) printf("HH: %lu, HG: %lu, GG: %lu, Total_Nblock: %lu\n", HH_Nblock, HG_Nblock, GG_Nblock, Total_Nblock);

  size_t ij_within_block = total_ij - blockIdx.x * blockDim.x;

  sdata[ij_within_block] = 0.0; sdata[ij_within_block + blockDim.x] = 0.0;
  //Initialize Blocksums//
  BlockEnergy[blockIdx.x] = 0.0; 
  BlockEnergy[blockIdx.x + Total_Nblock] = 0.0;

  //__shared__ bool Blockflag = false;

  const size_t NTotalComp = NComps.x;
  const size_t NHostComp  = NComps.y;
  //const size_t NGuestComp = NComps.z;

  size_t ij = total_ij; //relative ij (threadID) within the three types of blocks//
  
  if(blockIdx.x >= (HH_Nblock + HG_Nblock))
  {
    ij -= HG_Nblock * blockDim.x; //It doesn't belong to Host-Host/Host-Guest Interaction//
  }
  if(blockIdx.x  >= HH_Nblock)
  {
    ij -= HH_Nblock * blockDim.x; //It doesn't belong to Host-Host Interaction//
  }
  //Zhao's note: consider checking the Nblock for Guest-Guest As well here, if not good, trigger exception//
  // Manually fusing/collapsing the loop //
  size_t i = ij/chainsize;
  size_t j = ij%chainsize; // position in Old and New

  //printf("ij: %lu, i: %lu, j: %lu, trial: %lu, totalAtoms: %lu, totalthreads: %lu\n", ij,i,j,k,totalAtoms, totalthreads);
  size_t posi = i; size_t totalsize= 0;
  size_t startComp = 0; size_t endComp = 0;
  //If moved molecule = framework, then check HH/HG //
  //If moved molecule = adsorbate, then check HG/GG //
  if(blockIdx.x < HH_Nblock) //Host-Host Interaction//
  {
    startComp = 0; endComp = NHostComp;
  }
  else if(blockIdx.x >= (HH_Nblock + HG_Nblock)) //Guest-Guest Interaction//
  {
    startComp = NHostComp; endComp = NTotalComp;
  }
  else //Host-Guest Interaction//
  {
    if(ComponentID < NHostComp) //Moved molecule is a Framework species, read Adsorbate part//
    {
      startComp = NHostComp; endComp = NTotalComp;
    }
    else //Moved molecule is an Adsorbate species, read Framework part//
    {
      startComp = 0; endComp = NHostComp;
    }
  }

  size_t comp = startComp;
  for(size_t ijk = startComp; ijk < endComp; ijk++)
  {
    totalsize += System[ijk].size;
    if(posi >= System[ijk].size)
    {
      comp++;
      posi -= System[ijk].size;
    }
    else
    {break;}
  }

  //Also need to check the range of the components//
  //if host-host, then comp need to fall into the framework components//
  //if guest-guest, comp -> adsorbate components//
  //if host-guest, check the moved species//
  bool CompCheck = false;
  if(blockIdx.x < HH_Nblock) //Host-Host Interaction//
  {
    if(comp < NHostComp) CompCheck = true;
  }
  else if(blockIdx.x >= (HH_Nblock + HG_Nblock)) //Guest-Guest Interaction//
  {
    if((comp >= NHostComp) && (comp < NTotalComp)) CompCheck = true;
  }
  else //Host-Guest Interaction//
  {
    if(ComponentID < NHostComp) //Moved molecule is a Framework species, read Adsorbate part//
    {
      if((comp >= NHostComp) && (comp < NTotalComp)) CompCheck = true;
    }
    else //Moved molecule is an Adsorbate species, read Framework part//
    {
      if(comp < NHostComp) CompCheck = true;
    }
  }
  /*
  if(ij == 4740)
  {
    printf("total_ij: %lu, ij: %lu, comp: %lu, pos: %lu, CompCheck: %s\n", total_ij, ij, comp, posi, CompCheck ? "true" : "false");
  }
  */
  if(CompCheck)
  if(posi < System[comp].size)
  {
  const Atoms Component=System[comp];
  const double scaleA = Component.scale[posi];
  const double chargeA = Component.charge[posi];
  const double scalingCoulombA = Component.scaleCoul[posi];
  const size_t typeA = Component.Type[posi];
  const size_t MoleculeID = Component.MolID[posi];
  double2 tempy = {0.0, 0.0}; double tempdU = 0.0;
  if(!((MoleculeID == New.MolID[0]) &&(comp == ComponentID)) && Do_New) //ComponentID: Component ID for the molecule being translated
  {
    ///////////
    //  NEW  //
    ///////////
    double3 posvec = Component.pos[posi] - New.pos[j];
    PBC(posvec, Box.Cell, Box.InverseCell, Box.Cubic);
    double rr_dot = dot(posvec, posvec);
    double result[2] = {0.0, 0.0};
    if(rr_dot < FF.CutOffVDW)
    {
      const size_t typeB = New.Type[j];
      const double scaleB = New.scale[j];
      const double scaling = scaleA * scaleB;
      const size_t row = typeA*FF.size+typeB;
      const double FFarg[5] = {FF.epsilon[row], FF.sigma[row], FF.z[row], FF.shift[row], FF.C10[row]};
      VDW(FFarg, rr_dot, scaling, result, FF.Use1264);
      if(result[0] > FF.OverlapCriteria) { /*Blockflag = true;*/ flag[0] = true; }
      if(rr_dot < 0.01)                  { /*Blockflag = true;*/ flag[0] = true; } //DistanceCheck//
      tempy.x  += result[0];
      tempdU   += result[1];
    }

    if (!FF.noCharges && rr_dot < FF.CutOffCoul)
    {
      const double chargeB = New.charge[j];
      const double scalingCoulombB = New.scaleCoul[j];
      const double r = sqrt(rr_dot);
      const double scalingCoul = scalingCoulombA * scalingCoulombB;
      CoulombReal(chargeA, chargeB, r, scalingCoul, result, Box.Prefactor, Box.Alpha);
      tempy.y += result[0]; //prefactor merged in the CoulombReal function
    }
  }
  if(!((MoleculeID == Old.MolID[0]) &&(comp == ComponentID)) && Do_Old) //ComponentID: Component ID for the molecule being translated
  {
    ///////////
    //  OLD  //
    ///////////
    double3 posvec = Component.pos[posi] - Old.pos[j];
    PBC(posvec, Box.Cell, Box.InverseCell, Box.Cubic);
    double rr_dot = dot(posvec, posvec);
    double result[2] = {0.0, 0.0};
    if(rr_dot < FF.CutOffVDW)
    {
      const size_t typeB = Old.Type[j];
      const double scaleB = Old.scale[j];
      const double scaling = scaleA * scaleB;
      const size_t row = typeA*FF.size+typeB;
      const double FFarg[5] = {FF.epsilon[row], FF.sigma[row], FF.z[row], FF.shift[row], FF.C10[row]};
      VDW(FFarg, rr_dot, scaling, result, FF.Use1264);
      tempy.x  -= result[0];
      tempdU   -= result[1];
    }
    if (!FF.noCharges && rr_dot < FF.CutOffCoul)
    {
      const double chargeB = Old.charge[j];
      const double scalingCoulombB = Old.scaleCoul[j];
      const double r = sqrt(rr_dot);
      const double scalingCoul = scalingCoulombA * scalingCoulombB;
      CoulombReal(chargeA, chargeB, r, scalingCoul, result, Box.Prefactor, Box.Alpha);
      tempy.y -= result[0]; //prefactor merged in the CoulombReal function
    }
    //printf("BlockID: %i, threadID: %i, VDW: %.5f, Real: %.5f\n", blockIdx.x, threadIdx.x, tempy.x, tempy.y);
  }
  sdata[ij_within_block] = tempy.x; //sdata[ij_within_block].y = tempdU;
  sdata[ij_within_block + blockDim.x] = tempy.y;
  //if(total_ij == 4740) printf("ij: %lu, total_ij: %lu, VDW: %.5f, Real: %.5f\n", ij, total_ij, tempy.x, tempy.y);
  }
  __syncthreads();
  //Partial block sum//
  //if(!Blockflag)
  //{
    int shift_i=blockDim.x / 2;
    while(shift_i != 0)
    {
      if(cache_id < shift_i)
      {
        sdata[cache_id] += sdata[cache_id + shift_i];
        sdata[cache_id + blockDim.x] += sdata[cache_id + shift_i + blockDim.x];
      }
      __syncthreads();
      shift_i /= 2;
    }
    if(cache_id == 0)
    {
      //printf("BlockID: %i, VDW: %.5f, Real: %.5f\n", blockIdx.x, sdata[0], sdata[blockDim.x]);
      BlockEnergy[blockIdx.x]   = sdata[0]; 
      BlockEnergy[blockIdx.x + Total_Nblock] = sdata[blockDim.x]; //Shift it//
    }
  //}
}

__global__ void Calculate_Single_Body_Energy_VDWReal_LambdaChange(Boxsize Box, Atoms* System, Atoms Old, Atoms New, ForceField FF, double* BlockEnergy, size_t ComponentID, size_t totalAtoms, size_t chainsize, bool* flag, int3 Nblocks, bool Do_New, bool Do_Old, int3 NComps, double2 newScale)
{
  //divide species into Host-Host, Host-Guest, and Guest-Guest//
  //However, Host-Host and Guest-Guest are mutually exclusive//
  //If Host-Host, then there is no Guest-Guest//
  ///////////////////////////////////////////////////////
  //All variables passed here should be device pointers//
  ///////////////////////////////////////////////////////
  extern __shared__ double sdata[];
  int cache_id = threadIdx.x;
  size_t total_ij = blockIdx.x * blockDim.x + threadIdx.x;

  size_t HH_Nblock = static_cast<size_t>(Nblocks.x);
  size_t HG_Nblock = static_cast<size_t>(Nblocks.y);
  size_t GG_Nblock = static_cast<size_t>(Nblocks.z);
  size_t Total_Nblock = HH_Nblock + HG_Nblock + GG_Nblock; 

  //if(total_ij == 0) printf("HH: %lu, HG: %lu, GG: %lu, Total_Nblock: %lu\n", HH_Nblock, HG_Nblock, GG_Nblock, Total_Nblock);

  size_t ij_within_block = total_ij - blockIdx.x * blockDim.x;

  sdata[ij_within_block] = 0.0; sdata[ij_within_block + blockDim.x] = 0.0;
  //Initialize Blocksums//
  BlockEnergy[blockIdx.x] = 0.0; 
  BlockEnergy[blockIdx.x + Total_Nblock] = 0.0;

  //__shared__ bool Blockflag = false;

  const size_t NTotalComp = NComps.x;
  const size_t NHostComp  = NComps.y;
  //const size_t NGuestComp = NComps.z;

  size_t ij = total_ij; //relative ij (threadID) within the three types of blocks//
  
  if(blockIdx.x >= (HH_Nblock + HG_Nblock))
  {
    ij -= HG_Nblock * blockDim.x; //It doesn't belong to Host-Host/Host-Guest Interaction//
  }
  if(blockIdx.x  >= HH_Nblock)
  {
    ij -= HH_Nblock * blockDim.x; //It doesn't belong to Host-Host Interaction//
  }
  //Zhao's note: consider checking the Nblock for Guest-Guest As well here, if not good, trigger exception//
  // Manually fusing/collapsing the loop //
  size_t i = ij/chainsize;
  size_t j = ij%chainsize; // position in Old and New

  //printf("ij: %lu, i: %lu, j: %lu, trial: %lu, totalAtoms: %lu, totalthreads: %lu\n", ij,i,j,k,totalAtoms, totalthreads);
  size_t posi = i; size_t totalsize= 0;
  size_t startComp = 0; size_t endComp = 0;
  //If moved molecule = framework, then check HH/HG //
  //If moved molecule = adsorbate, then check HG/GG //
  if(blockIdx.x < HH_Nblock) //Host-Host Interaction//
  {
    startComp = 0; endComp = NHostComp;
  }
  else if(blockIdx.x >= (HH_Nblock + HG_Nblock)) //Guest-Guest Interaction//
  {
    startComp = NHostComp; endComp = NTotalComp;
  }
  else //Host-Guest Interaction//
  {
    if(ComponentID < NHostComp) //Moved molecule is a Framework species, read Adsorbate part//
    {
      startComp = NHostComp; endComp = NTotalComp;
    }
    else //Moved molecule is an Adsorbate species, read Framework part//
    {
      startComp = 0; endComp = NHostComp;
    }
  }

  size_t comp = startComp;
  for(size_t ijk = startComp; ijk < endComp; ijk++)
  {
    totalsize += System[ijk].size;
    if(posi >= System[ijk].size)
    {
      comp++;
      posi -= System[ijk].size;
    }
    else
    {break;}
  }

  //Also need to check the range of the components//
  //if host-host, then comp need to fall into the framework components//
  //if guest-guest, comp -> adsorbate components//
  //if host-guest, check the moved species//
  bool CompCheck = false;
  if(blockIdx.x < HH_Nblock) //Host-Host Interaction//
  {
    if(comp < NHostComp) CompCheck = true;
  }
  else if(blockIdx.x >= (HH_Nblock + HG_Nblock)) //Guest-Guest Interaction//
  {
    if((comp >= NHostComp) && (comp < NTotalComp)) CompCheck = true;
  }
  else //Host-Guest Interaction//
  {
    if(ComponentID < NHostComp) //Moved molecule is a Framework species, read Adsorbate part//
    {
      if((comp >= NHostComp) && (comp < NTotalComp)) CompCheck = true;
    }
    else //Moved molecule is an Adsorbate species, read Framework part//
    {
      if(comp < NHostComp) CompCheck = true;
    }
  }
  /*
  if(ij == 4740)
  {
    printf("total_ij: %lu, ij: %lu, comp: %lu, pos: %lu, CompCheck: %s\n", total_ij, ij, comp, posi, CompCheck ? "true" : "false");
  }
  */
  if(CompCheck)
  if(posi < System[comp].size)
  {
  const Atoms Component=System[comp];
  const double scaleA = Component.scale[posi];
  const double chargeA = Component.charge[posi];
  const double scalingCoulombA = Component.scaleCoul[posi];
  const size_t typeA = Component.Type[posi];
  const size_t MoleculeID = Component.MolID[posi];
  double2 tempy = {0.0, 0.0}; double tempdU = 0.0;
  if(!((MoleculeID == Old.MolID[0]) &&(comp == ComponentID)) && Do_Old) //ComponentID: Component ID for the molecule being translated
  {
    ///////////
    //  OLD  //
    ///////////
    double3 posvec = Component.pos[posi] - Old.pos[j];
    PBC(posvec, Box.Cell, Box.InverseCell, Box.Cubic);
    double rr_dot = dot(posvec, posvec);
    double result[2] = {0.0, 0.0};
    if(rr_dot < FF.CutOffVDW)
    {
      const size_t typeB = Old.Type[j];
      const double OldscaleB = Old.scale[j];
      const double NewscaleB = newScale.x;
      const double Oldscaling = scaleA * OldscaleB;
      const double Newscaling = scaleA * NewscaleB;
      const size_t row = typeA*FF.size+typeB;
      const double FFarg[5] = {FF.epsilon[row], FF.sigma[row], FF.z[row], FF.shift[row], FF.C10[row]};
      VDW(FFarg, rr_dot, Oldscaling, result, FF.Use1264);
      tempy.x  -= result[0];
      tempdU   -= result[1];
      //NEW here for fractional molecule//
      VDW(FFarg, rr_dot, Newscaling, result, FF.Use1264);
      tempy.x  += result[0];
      tempdU   += result[1];
      if(result[0] > FF.OverlapCriteria) { /*Blockflag = true;*/ flag[0] = true; }
      if(rr_dot < 0.01)                  { /*Blockflag = true;*/ flag[0] = true; } //DistanceCheck//
    }
    if (!FF.noCharges && rr_dot < FF.CutOffCoul)
    {
      const double chargeB = Old.charge[j];
      const double OldscalingCoulombB = Old.scaleCoul[j];
      const double NewscalingCoulombB = newScale.y;
      const double r = sqrt(rr_dot);
      const double OldscalingCoul = scalingCoulombA * OldscalingCoulombB;
      const double NewscalingCoul = scalingCoulombA * NewscalingCoulombB;
      CoulombReal(chargeA, chargeB, r, OldscalingCoul, result, Box.Prefactor, Box.Alpha);
      tempy.y -= result[0]; //prefactor merged in the CoulombReal function
      CoulombReal(chargeA, chargeB, r, NewscalingCoul, result, Box.Prefactor, Box.Alpha);
      tempy.y += result[0];
    }
  }
  sdata[ij_within_block] = tempy.x; //sdata[ij_within_block].y = tempdU;
  sdata[ij_within_block + blockDim.x] = tempy.y;
  //if(total_ij == 4740) printf("ij: %lu, total_ij: %lu, VDW: %.5f, Real: %.5f\n", ij, total_ij, tempy.x, tempy.y);
  }
  __syncthreads();
  //Partial block sum//
  //if(!Blockflag)
  //{
    int shift_i=blockDim.x / 2;
    while(shift_i != 0)
    {
      if(cache_id < shift_i)
      {
        sdata[cache_id] += sdata[cache_id + shift_i];
        sdata[cache_id + blockDim.x] += sdata[cache_id + shift_i + blockDim.x];
      }
      __syncthreads();
      shift_i /= 2;
    }
    if(cache_id == 0)
    {
      //printf("BlockID: %i, VDW: %.5f, Real: %.5f\n", blockIdx.x, sdata[0], sdata[blockDim.x]);
      BlockEnergy[blockIdx.x]   = sdata[0]; 
      BlockEnergy[blockIdx.x + Total_Nblock] = sdata[blockDim.x]; //Shift it//
    }
  //}
}


__global__ void Energy_difference_LambdaChange(Boxsize Box, Atoms* System, Atoms Old, ForceField FF, double* BlockEnergy, size_t ComponentID, size_t totalAtoms, size_t chainsize, size_t HG_Nblock, size_t GG_Nblock, int3 NComps, bool* flag, double2 newScale)
{
  ///////////////////////////////////////////////////////
  //All variables passed here should be device pointers//
  ///////////////////////////////////////////////////////
  extern __shared__ double sdata[]; //shared memory for partial sum, energy + dUdlambda//
  int cache_id = threadIdx.x;
  size_t total_ij = blockIdx.x * blockDim.x + threadIdx.x;

  size_t ij_within_block = total_ij - blockIdx.x * blockDim.x;

  sdata[ij_within_block] = 0.0; sdata[ij_within_block + blockDim.x] = 0.0;
  //Initialize Blocky and BlockdUdlambda//
  BlockEnergy[blockIdx.x] = 0.0; BlockEnergy[blockIdx.x + HG_Nblock + GG_Nblock] = 0.0;
  //BlockdUdlambda[blockIdx.x] = 0.0;

  __shared__ bool Blockflag;
  if(threadIdx.x == 0) Blockflag = false;
  __syncthreads();

  const size_t NTotalComp = NComps.x; //Zhao's note: need to change here for multicomponent (Nguest comp > 1)
  const size_t NHostComp  = NComps.y;
  //const size_t NGuestComp = NComps.z;

  size_t ij = total_ij;
  if(blockIdx.x >= HG_Nblock)
  {
    ij -= HG_Nblock * blockDim.x; //It belongs to the Guest-Guest Interaction//
  }
  // Manually fusing/collapsing the loop //
  size_t i = ij/chainsize;
  size_t j = ij%chainsize; //+ ij/totalAtoms; // position in Old and New

  //printf("ij: %lu, i: %lu, j: %lu, trial: %lu, totalAtoms: %lu, totalthreads: %lu\n", ij,i,j,k,totalAtoms, totalthreads);
  size_t posi = i; size_t totalsize= 0;
  size_t startComp = 0; size_t endComp = 0;
  if(blockIdx.x < HG_Nblock) //Host-Guest Interaction//
  {
    startComp = 0; endComp = NHostComp;
  }
  else //Guest-Guest Interaction//
  {
    startComp = NHostComp; endComp = NTotalComp;
  }
  size_t comp = startComp;
  for(size_t ijk = startComp; ijk < endComp; ijk++)
  {
    totalsize += System[ijk].size;
    if(posi >= System[ijk].size)
    {
      comp++;
      posi -= System[ijk].size;
    }
    else
    {break;}
  }
  //Also need to check the range of the components//
  //if host-guest, then comp need to fall into the framework components//
  bool CompCheck = false;
  if(blockIdx.x < HG_Nblock)
  {
    if(comp < NHostComp) CompCheck = true;
  }
  else //Guest-Guest interaction//
  {
    if((comp >= NHostComp) && (comp < NTotalComp)) CompCheck = true;
  }


  if(posi < System[comp].size && CompCheck)
  {
    const Atoms Component=System[comp];
    const double scaleA = Component.scale[posi];
    const double chargeA = Component.charge[posi];
    const double scalingCoulombA = Component.scaleCoul[posi];
    const size_t typeA = Component.Type[posi];
    const size_t MoleculeID = Component.MolID[posi];
    double tempy = 0.0; double tempdU = 0.0;
    if(!((MoleculeID == Old.MolID[0]) &&(comp == ComponentID))) //ComponentID: Component ID for the molecule being translated
    {
      ///////////
      //  NEW  //
      ///////////
      double3 posvec = Component.pos[posi] - Old.pos[j]; 
      PBC(posvec, Box.Cell, Box.InverseCell, Box.Cubic);
      double rr_dot = dot(posvec, posvec);
      double result[2];
      if(rr_dot < FF.CutOffVDW)
      {
        const size_t typeB = Old.Type[j];
        const double OldscaleB = Old.scale[j];
        const double NewscaleB = newScale.x; //VDW part of the scale//
        const double Oldscaling = scaleA * OldscaleB;
        const double Newscaling = scaleA * NewscaleB;
        const size_t row = typeA*FF.size+typeB;
        const double FFarg[5] = {FF.epsilon[row], FF.sigma[row], FF.z[row], FF.shift[row], FF.C10[row]};
        VDW(FFarg, rr_dot, Oldscaling, result, FF.Use1264);
        tempy  -= result[0];
        tempdU -= result[1];
        VDW(FFarg, rr_dot, Newscaling, result, FF.Use1264);
        if(result[0] > FF.OverlapCriteria){ Blockflag = true; flag[0] = true;}
        tempy  += result[0];
        tempdU += result[1];
      }
      if (!FF.noCharges && rr_dot < FF.CutOffCoul)
      {
        const double chargeB = Old.charge[j];
        const double OldscalingCoulombB = Old.scaleCoul[j];
        const double NewscalingCoulombB = newScale.y; //Coulomb part of the scale//
        const double r = sqrt(rr_dot);
        const double OldscalingCoul = scalingCoulombA * OldscalingCoulombB;
        const double NewscalingCoul = scalingCoulombA * NewscalingCoulombB;
        CoulombReal(chargeA, chargeB, r, OldscalingCoul, result, Box.Prefactor, Box.Alpha);
        tempy -= result[0]; 
        CoulombReal(chargeA, chargeB, r, NewscalingCoul, result, Box.Prefactor, Box.Alpha);
        tempy += result[0];
      }
    }
    sdata[ij_within_block] = tempy; //sdata[ij_within_block].y = tempdU;
  }
  __syncthreads();
  //Partial block sum//
  if(!Blockflag)
  {
    int i=blockDim.x / 2;
    while(i != 0)
    {
      if(cache_id < i)
      {
        sdata[cache_id] += sdata[cache_id + i];
        sdata[cache_id + blockDim.x] += sdata[cache_id + i + blockDim.x];
      }
      __syncthreads();
      i /= 2;
    }
    if(cache_id == 0)
    {
      //printf("BlockID: %i, VDW: %.5f, Real: %.5f\n", blockIdx.x, sdata[0], sdata[blockDim.x]);
      BlockEnergy[blockIdx.x]   = sdata[0]; //BlockdUdlambda[blockIdx.x] = sdata[0].y;
      BlockEnergy[blockIdx.x + HG_Nblock + GG_Nblock] = sdata[blockDim.x]; //Shift it//
    }
  }
}

__global__ void Calculate_Multiple_Trial_Energy_VDWReal(Boxsize Box, Atoms* System, Atoms NewMol, ForceField FF, double* Blocksum, size_t ComponentID, size_t totalAtoms, bool* flag, size_t totalthreads, size_t chainsize, size_t NblockForTrial, size_t HG_Nblock, int3 NComps, int2* ExcludeList)
{
  //Dividing Nblocks into Nblocks for host-guest and for guest-guest//
  //NblockForTrial = HG_Nblock + GG_Nblock;
  //Separating VDW + Real, if a trial needs 5 block (cuda blocks)
  //In the Blocksum array, it will use the first 5 doubles for VDW, the later 5 doubles for Real//
  //This is slightly confusing, don't be fooled, elements in Blocksum != cuda blocks!!!! //
  ///////////////////////////////////////////////////////
  //All variables passed here should be device pointers//
  ///////////////////////////////////////////////////////
  extern __shared__ double sdata[]; //shared memory for partial sum//
  int cache_id = threadIdx.x;
  size_t trial = blockIdx.x/NblockForTrial;
  size_t total_ij = blockIdx.x * blockDim.x + threadIdx.x;
  size_t ij = total_ij - trial * NblockForTrial * blockDim.x;

  //size_t ij_within_block = total_ij - blockIdx.x * blockDim.x;

  size_t trial_blockID = blockIdx.x - NblockForTrial * trial;

  sdata[threadIdx.x] = 0.0; sdata[threadIdx.x + blockDim.x] = 0.0;
  //Initialize Blocksum//
  size_t StoreId = blockIdx.x + trial * NblockForTrial;
  if(cache_id == 0) { Blocksum[StoreId] = 0.0; Blocksum[StoreId + NblockForTrial] = 0.0; }

  //__shared__ bool Blockflag = false;

  if(trial_blockID >= HG_Nblock)
    ij -= HG_Nblock * blockDim.x; //It belongs to the Guest-Guest Interaction//
  // Manually fusing/collapsing the loop //
  size_t i = ij/chainsize; //ij is the thread id within the trial, just divide by chainsize to get the true i (atom id)
  size_t j = trial*chainsize + ij%chainsize; // position in NewMol
  //printf("ij: %lu, i: %lu, j: %lu, trial: %lu, totalAtoms: %lu, totalthreads: %lu\n", ij,i,j,k,totalAtoms, totalthreads);
  const size_t NTotalComp = NComps.x; 
  const size_t NHostComp  = NComps.y;
  //const size_t NGuestComp = NComps.z;
 
  size_t posi = i; size_t totalsize= 0;
  size_t startComp = 0; size_t endComp = 0;

  //if posi exceeds the number of atoms in their components, stop//
  size_t NFrameworkAtoms = 0; size_t NAdsorbateAtoms = 0;
  for(size_t ijk = 0;         ijk < NHostComp;  ijk++) NFrameworkAtoms += System[ijk].size;
  for(size_t ijk = NHostComp; ijk < NTotalComp; ijk++) NAdsorbateAtoms += System[ijk].size;
  //Skip calculation if the block is for Host-Guest, and the posi is greater than or equal to N_FrameworkAtoms//
  //It is equal to 
  //if((posi >= NFrameworkAtoms) && (trial_blockID < HG_Nblock)) continue;
  if((posi < NFrameworkAtoms) || !(trial_blockID < HG_Nblock))
  {
  if(trial_blockID < HG_Nblock) //Host-Guest Interaction//
  {
    startComp = 0; endComp = NHostComp;
  }
  else //Guest-Guest Interaction//
  {
    startComp = NHostComp; endComp = NTotalComp;
  }
  size_t comp = startComp;
  //printf("%lu, %lu\n", System[0].size, System[1].size);

  for(size_t ijk = startComp; ijk < endComp; ijk++)
  {
    totalsize += System[ijk].size;
    if(posi >= System[ijk].size)
    {
      comp++;
      posi -= System[ijk].size;
    }
    else
    {break;}
  }

  //Also need to check the range of the components//
  //if host-guest, then comp need to fall into the framework components//
  bool CompCheck = false;
  if(trial_blockID < HG_Nblock)
  {
    if(comp < NHostComp) CompCheck = true;
  }
  else //Guest-Guest interaction//
  {
    if((comp >= NHostComp) && (comp < NTotalComp)) CompCheck = true;
  }

  if(CompCheck)
  if(posi < System[comp].size)
  {
    const Atoms Component=System[comp];
    const double scaleA = Component.scale[posi];
    const double chargeA = Component.charge[posi];
    const double scalingCoulombA = Component.scaleCoul[posi];
    const size_t typeA = Component.Type[posi];
    const size_t MoleculeID = System[comp].MolID[posi];

    //printf("i: %lu, posi: %lu, size1: %lu, size2: %lu\n", i, posi, System[0].size, System[1].size);

    double2 tempy = {0.0, 0.0};
    bool ConsiderThisMolecule = true;
    //Checking the first element of the ExcludeList to Ignore specific component/molecule//
    if(comp == ExcludeList[0].x && MoleculeID == ExcludeList[0].y) ConsiderThisMolecule = false;
    if((MoleculeID == NewMol.MolID[0]) &&(comp == ComponentID))    ConsiderThisMolecule = false;

    if(ConsiderThisMolecule)
    {
      double3 posvec = Component.pos[posi] - NewMol.pos[j];
      PBC(posvec, Box.Cell, Box.InverseCell, Box.Cubic);
      const double rr_dot = dot(posvec, posvec);
      if(rr_dot < FF.CutOffVDW)
      {
        double result[2] = {0.0, 0.0};
        const size_t typeB = NewMol.Type[j];
        const double scaleB = NewMol.scale[j];
        const double scaling = scaleA * scaleB;
        const size_t row = typeA*FF.size+typeB;
        //printf("typeA: %lu, typeB: %lu, FF.size: %lu, row: %lu\n", typeA, typeB, FF.size, row);
        const double FFarg[5] = {FF.epsilon[row], FF.sigma[row], FF.z[row], FF.shift[row], FF.C10[row]};
        VDW(FFarg, rr_dot, scaling, result, FF.Use1264); 
        if(result[0] > FF.OverlapCriteria){ flag[trial]=true; }
        if(rr_dot < 0.01) {flag[trial]=true; } //DistanceCheck//
        tempy.x += result[0];
        //DEBUG//
        /*
        if(CYCLE == 28981 && comp != 0 && trial == 0)
        {
          printf("GG PAIR: total_ij: %lu, ij: %lu, posi: %lu, typeA: %lu, comp: %lu, ENERGY: %.5f\n", total_ij, ij, posi, typeA, comp, result[0]);
        }
        */
      }

      //if (FF.VDWRealBias && !FF.noCharges && rr_dot < FF.CutOffCoul)
      if (!FF.noCharges && rr_dot < FF.CutOffCoul)
      {
        const double chargeB = NewMol.charge[j];
        const double scalingCoulombB = NewMol.scaleCoul[j];
        const double r = sqrt(rr_dot);
        const double scalingCoul = scalingCoulombA * scalingCoulombB;
        double resultCoul[2] = {0.0, 0.0};
        CoulombReal(chargeA, chargeB, r, scalingCoul, resultCoul, Box.Prefactor, Box.Alpha);
        tempy.y += resultCoul[0]; //prefactor merged in the CoulombReal function
      }
    }
    //if((trial_blockID >= HG_Nblock) && (tempy > 1e-10))
    //  printf("Guest-Guest, comp = %lu, trial: %lu, posi = %lu, data: %.5f\n", comp, j, posi, tempy);
    sdata[threadIdx.x] = tempy.x; sdata[threadIdx.x + blockDim.x] = tempy.y;
  }
  }
  __syncthreads();
  //Partial block sum//
  //if(!Blockflag)
  //{
    int reductionsize=blockDim.x / 2;
    while(reductionsize != 0) 
    {
      if(cache_id < reductionsize) 
      {
        sdata[cache_id] += sdata[cache_id + reductionsize];
        sdata[cache_id + blockDim.x] += sdata[cache_id + reductionsize + blockDim.x];
      }
      __syncthreads();
      reductionsize /= 2;
    }
    if(cache_id == 0) 
    {
     Blocksum[StoreId] = sdata[0];
     Blocksum[StoreId + NblockForTrial] = sdata[blockDim.x];
     //if(trial_blockID >= HG_Nblock) 
    //printf("GG, trial: %lu, BlockID: %lu, data: %.5f\n", trial, blockIdx.x, sdata[0]);
    }
  //}
}

__device__ void VDWCoulEnergy_Total(Boxsize Box, Atoms ComponentA, Atoms ComponentB, ForceField FF, bool* flag, double2& tempy, size_t posA, size_t posB, size_t compA, size_t compB, bool UseOffset)
{
  //compA may go beyond the bound, if this happens, check if compA + 1 goes beyond endcompA//
  size_t OffsetA         = 0;
  if(UseOffset) OffsetA  = ComponentA.Allocate_size / 2; //Read the positions shifted to the later half of the storage//
  const double scaleA          = ComponentA.scale[posA];
  const double chargeA         = ComponentA.charge[posA];
  const double scalingCoulombA = ComponentA.scaleCoul[posA];
  const size_t typeA           = ComponentA.Type[posA];

  const double3 PosA = ComponentA.pos[posA + OffsetA];

  size_t OffsetB         = 0;
  if(UseOffset) OffsetB  = ComponentB.Allocate_size / 2; //Read the positions shifted to the later half of the storage//
  const double scaleB          = ComponentB.scale[posB];
  const double chargeB         = ComponentB.charge[posB];
  const double scalingCoulombB = ComponentB.scaleCoul[posB];
  const size_t typeB           = ComponentB.Type[posB];
  const double3 PosB = ComponentB.pos[posB + OffsetB];

  //printf("thread: %lu, i:%lu, j:%lu, comp: %lu, posi: %lu\n", ij,i,j,comp, posi);
  double3 posvec = PosA - PosB;
  PBC(posvec, Box.Cell, Box.InverseCell, Box.Cubic);
  const double rr_dot = dot(posvec, posvec);
  if(rr_dot < FF.CutOffVDW)
  {
    double result[2] = {0.0, 0.0};
    const double scaling = scaleA * scaleB;
    const size_t row = typeA*FF.size+typeB;
    const double FFarg[5] = {FF.epsilon[row], FF.sigma[row], FF.z[row], FF.shift[row], FF.C10[row]};
    VDW(FFarg, rr_dot, scaling, result, FF.Use1264);
    if(result[0] > FF.OverlapCriteria){ flag[0]=true;}
    if(rr_dot < 0.01) { flag[0]=true; } //DistanceCheck//
    //if(result[0] > FF.OverlapCriteria || rr_dot < 0.01) printf("OVERLAP IN KERNEL!\n");
    tempy.x += result[0];
  }
  //Coulombic (REAL)//
  if (!FF.noCharges && rr_dot < FF.CutOffCoul)
  {
    const double r = sqrt(rr_dot);
    const double scalingCoul = scalingCoulombA * scalingCoulombB;
    double resultCoul[2] = {0.0, 0.0};
    CoulombReal(chargeA, chargeB, r, scalingCoul, resultCoul, Box.Prefactor, Box.Alpha);
    tempy.y += resultCoul[0]; //prefactor merged in the CoulombReal function
  }
}


__device__ void determine_comp_and_Atomindex_from_thread(Atoms* System, size_t& Atom, size_t& comp, size_t startComponent, size_t endComponent)
{
  /*
  //size_t count = Atom;
  comp = startComponent;
  for(size_t ijk = startComponent; ijk < endComponent; ijk++)
  {
    //totalsize += d_a[ijk].size;
    if(Atom >= System[ijk].size)
    {
      Atom -= System[ijk].size;
      comp ++;
    }
    else
    {
      //Atom = count;
      //comp = ijk;
      break;
    }
  }
  */
  size_t count = Atom;
  comp = startComponent;
  for(size_t ijk = startComponent; ijk < endComponent; ijk++)
  {
    //totalsize += d_a[ijk].size;
    if(count >= System[ijk].size)
    {
      count -= System[ijk].size;
      //comp ++;
    }
    else
    {
      Atom = count;
      comp = ijk;
      break;
    }
  }
  //return {(int) Atom, (int) comp};
}

__device__ void determine_comp_and_Molindex_from_thread(Atoms* System, size_t& Mol, size_t& comp, size_t startComponent, size_t endComponent)
{
  for(size_t ijk = startComponent; ijk < endComponent; ijk++)
  {
    size_t Mol_ijk = System[ijk].size / System[ijk].Molsize;
    //totalsize     += Mol_ijk;
    if(Mol >= Mol_ijk)
    {
      comp++;
      Mol -= Mol_ijk;
    }
    else 
    {
      break;
    }
  }
}

__global__ void TotalVDWRealCoulomb(Boxsize Box, Atoms* System, ForceField FF, double* Blocksum, bool* flag, size_t InteractionPerThread, bool UseOffset, int3 BLOCK, int3 NComponents, size_t NFrameworkAtoms, size_t NAdsorbateAtoms, size_t NFrameworkZero_ExtraFramework, bool ConsiderIntra)
{
  extern __shared__ double sdata[]; //shared memory for partial sum//

  size_t Nblock = BLOCK.x + BLOCK.y + BLOCK.z;
  size_t HH_Nblock = BLOCK.x;
  size_t HG_Nblock = BLOCK.y;
  //size_t GG_Nblock = BLOCK.z; //currently not used//

  int cache_id = threadIdx.x;

  size_t THREADIdx = blockIdx.x * blockDim.x + threadIdx.x; if(THREADIdx > NFrameworkZero_ExtraFramework)
 
  sdata[threadIdx.x] = 0.0;
  sdata[threadIdx.x + blockDim.x] = 0.0;

  //Initialize Blocksum//
  if(cache_id == 0)
  {Blocksum[blockIdx.x] = 0.0; Blocksum[blockIdx.x + Nblock] = 0.0; }
 
    //Aij and Bij indicate the starting positions for the objects in the pairwise interaction//
  size_t AtomA = 0; size_t AtomB = 0;
  size_t MolA  = 0; size_t MolB  = 0;
  size_t compA = 0; size_t compB = 0;
  double2 tempy = {0.0, 0.0};

  size_t HH_Threads = HH_Nblock * blockDim.x;
  size_t HG_Threads = HG_Nblock * blockDim.x;
  //size_t GG_Threads = GG_Nblock * blockDim.x; //currently not used//

    for(size_t i = 0; i != InteractionPerThread; i++)
    {
      if(blockIdx.x < HH_Nblock)
      {
        size_t InteractionIdx = THREADIdx * InteractionPerThread + i;
        if(ConsiderIntra) //All Framework atom vs. All Framework atom//
        {
          AtomA = NFrameworkAtoms - 2 - std::floor(std::sqrt(-8*(int) InteractionIdx + 4*NFrameworkAtoms*(NFrameworkAtoms-1)-7)/2.0 - 0.5);
          AtomB = InteractionIdx + AtomA + 1 - NFrameworkAtoms*(NFrameworkAtoms-1)/2 + (NFrameworkAtoms-AtomA)*((NFrameworkAtoms-AtomA)-1)/2;
        determine_comp_and_Atomindex_from_thread(System, AtomA, compA, 0, NComponents.y);
        determine_comp_and_Atomindex_from_thread(System, AtomB, compB, 0, NComponents.y);
        }
        //If you have more than 1 framework components, then the following two conditions will always be there//
        else 
        {  
          if(InteractionIdx < NFrameworkZero_ExtraFramework) //Framework comp 0 vs. other framework atoms//
          {
            AtomA  = InteractionIdx % System[0].size; //Framework Component 0 Atom//
            AtomB  = InteractionIdx / System[0].size; //Framework Component >0 Atom//
            determine_comp_and_Atomindex_from_thread(System, AtomA, compA, 0, NComponents.y);
            determine_comp_and_Atomindex_from_thread(System, AtomB, compB, 1, NComponents.y);
          }
          else 
          {
            size_t NExtraFrameworkAtoms = NFrameworkAtoms - System[0].size;
            size_t InteractionIdx = THREADIdx * InteractionPerThread + i - NFrameworkZero_ExtraFramework;
            AtomA = NExtraFrameworkAtoms - 2 - std::floor(std::sqrt(-8*(int) InteractionIdx + 4*NExtraFrameworkAtoms*(NExtraFrameworkAtoms-1)-7)/2.0 - 0.5);
            AtomB = InteractionIdx + AtomA + 1 - NExtraFrameworkAtoms*(NExtraFrameworkAtoms-1)/2 + (NExtraFrameworkAtoms-AtomA)*((NExtraFrameworkAtoms-AtomA)-1)/2;
            determine_comp_and_Atomindex_from_thread(System, AtomA, compA, 1, NComponents.y);
            determine_comp_and_Atomindex_from_thread(System, AtomB, compB, 1, NComponents.y);
            //DEBUG//printf("THERE IS NExtraFrameworkAtoms x NExtraFrameworkAtoms INTERACTIONS, THREADIdx: %lu, blockIdx.x: %lu, threadIdx.x: %lu\n", THREADIdx, blockIdx.x, threadIdx.x);
          }
        }
      }
      else if(blockIdx.x < (HG_Nblock + HH_Nblock)) //Host-Guest//
      {
        //This thread belongs to the Host-Guest_threads//
        size_t InteractionIdx = (THREADIdx - HH_Threads) * InteractionPerThread + i;
        AtomA  = InteractionIdx / NAdsorbateAtoms; //Framework Atom//
        AtomB  = InteractionIdx % NAdsorbateAtoms; //Adsorbate Atom//

        determine_comp_and_Atomindex_from_thread(System, AtomA, compA, 0, NComponents.y);
        determine_comp_and_Atomindex_from_thread(System, AtomB, compB, NComponents.y, NComponents.x);
      }
      else //Guest-Guest//
      {
        size_t InteractionIdx = (THREADIdx - HH_Threads - HG_Threads) * InteractionPerThread + i;
        AtomA = NAdsorbateAtoms - 2 - std::floor(std::sqrt(-8*(int) InteractionIdx + 4*NAdsorbateAtoms*(NAdsorbateAtoms-1)-7)/2.0 - 0.5);
        AtomB = InteractionIdx + AtomA + 1 - NAdsorbateAtoms*(NAdsorbateAtoms-1)/2 + (NAdsorbateAtoms-AtomA)*((NAdsorbateAtoms-AtomA)-1)/2;

        determine_comp_and_Atomindex_from_thread(System, AtomA, compA, NComponents.y, NComponents.x);
        determine_comp_and_Atomindex_from_thread(System, AtomB, compB, NComponents.y, NComponents.x);
      }
      MolA = System[compA].MolID[AtomA];
      MolB = System[compB].MolID[AtomB];
      if(AtomA >= System[compA].size || AtomB >= System[compB].size) continue;
      if(!ConsiderIntra && (MolA == MolB) && (compA == compB)) continue;

      const Atoms ComponentA = System[compA];
      const Atoms ComponentB = System[compB];
      VDWCoulEnergy_Total(Box, ComponentA, ComponentB, FF, flag, tempy, AtomA, AtomB, compA, compB, UseOffset);
    }

  
  sdata[threadIdx.x] = tempy.x; 
  sdata[threadIdx.x + blockDim.x] = tempy.y;

  __syncthreads();
  //Partial block sum//
  int reductionsize=blockDim.x / 2;
  while(reductionsize != 0)
  {
    if(cache_id < reductionsize)
    {
      sdata[cache_id] += sdata[cache_id + reductionsize];
      sdata[cache_id + blockDim.x] += sdata[cache_id + reductionsize + blockDim.x];
    }
    __syncthreads();
    reductionsize /= 2;
  }
  if(cache_id == 0)
  {
    Blocksum[blockIdx.x] = sdata[0];
    Blocksum[blockIdx.x + Nblock] = sdata[blockDim.x];
  }
  
}

//Zhao's note: here the totMol does not consider framework atoms, ONLY Adsorbates//
MoveEnergy Total_VDW_Coulomb_Energy(Simulations& Sim, Components& SystemComponents, ForceField FF, bool UseOffset)
{
  size_t NHostAtom = 0; size_t NGuestAtom = 0;
  for(size_t i = 0; i < SystemComponents.NComponents.y; i++)
    NHostAtom += SystemComponents.Moleculesize[i] * SystemComponents.NumberOfMolecule_for_Component[i];
  for(size_t i = SystemComponents.NComponents.y; i < SystemComponents.NComponents.x; i++)
    NGuestAtom+= SystemComponents.Moleculesize[i] * SystemComponents.NumberOfMolecule_for_Component[i];

  bool ConsiderIntra = false;
  size_t HH_TotalThreads = 0; //if(ConsiderHostHost) HH_TotalThreads = NHostAtom * NHostAtom / 2;
  size_t NFrameworkZero_ExtraFramework = 0;
  if(ConsiderIntra) //Atom-Atom//
  {
    HH_TotalThreads = NHostAtom * (NHostAtom - 1) / 2;
  }
  else //if molecule-intra interactions are not considered, do component 0 x component 1-n_framework + component 1-n_framework x component 1-n_framework//
  {
    //printf("THERE IS MORE THAN 1 FRAMEWORK COMPONENTS\n");
    size_t NFrameworkComponentZeroAtoms = SystemComponents.Moleculesize[0] * SystemComponents.NumberOfMolecule_for_Component[0];
    size_t NExtraFrameworkAtoms = NHostAtom - NFrameworkComponentZeroAtoms;
    NFrameworkZero_ExtraFramework = NFrameworkComponentZeroAtoms * NExtraFrameworkAtoms;
    HH_TotalThreads = NFrameworkZero_ExtraFramework; //component 0 x component 1-n_framework
    
    HH_TotalThreads+= NExtraFrameworkAtoms * (NExtraFrameworkAtoms - 1) / 2; //component 1-n_framework x component 1-n_framework//
    //printf("Framework Comp Zero Atoms: %zu, Other Comp Atoms: %zu\n", NFrameworkComponentZeroAtoms, NExtraFrameworkAtoms);
    //printf("NFrameworkZero_ExtraFramework interactions: %zu, NExtraFrameworkAtoms * (NExtraFrameworkAtoms - 1) / 2: %zu\n", NFrameworkZero_ExtraFramework, NExtraFrameworkAtoms * (NExtraFrameworkAtoms - 1) / 2);
  }

  size_t HG_TotalThreads = NHostAtom * NGuestAtom; 
  size_t GG_TotalThreads = NGuestAtom * (NGuestAtom - 1) / 2; //GG_TotalThreads =  * NGuestAtom / 2;
  size_t InteractionPerThread = 100;

  size_t HHThreadsNeeded = HH_TotalThreads / InteractionPerThread + (HH_TotalThreads % InteractionPerThread == 0 ? 0 : 1);
  size_t HGThreadsNeeded = HG_TotalThreads / InteractionPerThread + (HG_TotalThreads % InteractionPerThread == 0 ? 0 : 1);
  size_t GGThreadsNeeded = GG_TotalThreads / InteractionPerThread + (GG_TotalThreads % InteractionPerThread == 0 ? 0 : 1);

  size_t HH_Nthread=0; size_t HH_Nblock=0; Setup_threadblock(HHThreadsNeeded, HH_Nblock, HH_Nthread);
  size_t HG_Nthread=0; size_t HG_Nblock=0; Setup_threadblock(HGThreadsNeeded, HG_Nblock, HG_Nthread);
  size_t GG_Nthread=0; size_t GG_Nblock=0; Setup_threadblock(GGThreadsNeeded, GG_Nblock, GG_Nthread);
  MoveEnergy E;
  
  if((HH_Nblock + HG_Nblock + GG_Nblock) == 0) return E;
  size_t Nblock = 0; size_t Nthread = 0;
  //Setup_threadblock(Host_threads + Guest_threads, Nblock, Nthread);
  Nthread = std::max(GG_Nthread, HG_Nthread);
  if(HH_Nthread > Nthread) Nthread = HH_Nthread;

  if(Nblock*2 > Sim.Nblocks)
  {
    printf("More blocks for block sum is needed\n");
    cudaMalloc(&Sim.Blocksum, 2*Nblock * sizeof(double));
  }

  int3 BLOCKS = {HH_Nblock, HG_Nblock, GG_Nblock};

  //Calculate the energy of the new systems//
  //Host-Guest + Guest-Guest//
  Nblock = HH_Nblock + HG_Nblock + GG_Nblock;
  //printf("Atoms: %zu %zu\n", NHostAtom, NGuestAtom);
  //printf("Interactions: %zu %zu %zu\n", HH_TotalThreads, HG_TotalThreads, GG_TotalThreads);
  //printf("Nblock %zu, blocks: %zu %zu %zu, threads needed: %zu %zu %zu, Nthread: %zu\n", Nblock, HH_Nblock, HG_Nblock, GG_Nblock, HHThreadsNeeded, HGThreadsNeeded, GGThreadsNeeded, Nthread);

  //Set Overlap Flag//
  cudaMemset(Sim.device_flag, false, sizeof(bool));
 
  TotalVDWRealCoulomb<<<Nblock, Nthread, 2 * Nthread * sizeof(double)>>>(Sim.Box, Sim.d_a, FF, Sim.Blocksum, Sim.device_flag, InteractionPerThread, UseOffset, BLOCKS, SystemComponents.NComponents, NHostAtom, NGuestAtom, NFrameworkZero_ExtraFramework, ConsiderIntra);
  checkCUDAErrorEwald("WRONG TOTAL VDW+REAL ENERGY\n");

  cudaDeviceSynchronize();  

  //printf("Total VDW + Real, Nblock = %zu, Nthread = %zu, Host: %zu, Guest: %zu, Allocated size: %zu\n", Nblock, Nthread, Host_threads, Guest_threads, Sim.Nblocks);
  //Zhao's note: consider using the flag to check for overlap here//
  //printf("Total Thread: %zu, Nblock: %zu, Nthread: %zu\n", Host_threads + Guest_threads, Nblock, Nthread);
  double BlockE[Nblock*2]; cudaMemcpy(BlockE, Sim.Blocksum, Nblock*2 * sizeof(double), cudaMemcpyDeviceToHost);

  for(size_t id = 0; id < HH_Nblock; id++) E.HHVDW += BlockE[id];
  for(size_t id = HH_Nblock; id < HH_Nblock + HG_Nblock; id++) E.HGVDW += BlockE[id];
  for(size_t id = HH_Nblock + HG_Nblock; id < Nblock; id++) E.GGVDW += BlockE[id];

  for(size_t id = Nblock; id < Nblock + HH_Nblock; id++) E.HHReal += BlockE[id];
  for(size_t id = Nblock + HH_Nblock; id < Nblock + HH_Nblock + HG_Nblock; id++) E.HGReal += BlockE[id];
  for(size_t id = Nblock + HH_Nblock + HG_Nblock; id < Nblock+Nblock; id++) E.GGReal += BlockE[id];
  //printf("GPU VDW REAL ENERGY:\n"); E.print();

  return E;
}


__global__ void REZERO_VALS(double* vals, size_t size)
{
  for(size_t i = 0; i < size; i++) vals[i] = 0.0;
}

//################################################################################################//
//   Precomputed framework ENERGY GRID over one unit cell (RASPA2 MakeGrid/MakeASCIGrid parity)   //
//                                                                                                //
//   Computed ONCE before any MC cycle (hooked in main.cpp after the INITIAL energy check, when   //
//   the box holds only the framework, atoms are on the device, and the Ewald framework           //
//   structure factors have just been built by Check_Simulation_Energy/Allocate_Copy_Ewald_Vector)//
//                                                                                                //
//   Grid geometry follows RASPA2 grids.c:462-498 exactly:                                        //
//     - rectangular box enclosing ONE unit cell: Size = (|ax|+|bx|+|cx|, ...), negative          //
//       components accumulate into Shift;                                                        //
//     - N = (int)(Size/Spacing), bumped to odd; Delta = Size/N; N+1 inclusive planes per axis;   //
//     - point (i,j,k) at pos = Shift + (i,j,k)*Delta; loop order i->j->k (z innermost);          //
//     - energies evaluated with minimum-image over the FULL supercell (PBC), like RASPA2.        //
//                                                                                                //
//   Per VDW probe type (RASPA2 "GridTypes"): U = sum over framework atoms of VDW(probe,atom)     //
//   within CutOffVDW, plus the analytic gradient (RASPA2 CalculateDerivativesAtPositionVDW).     //
//   Coulomb grid (unit +1e probe, RASPA2 CalculateDerivativesAtPositionReal):                    //
//     E_real  = Prefactor * q_B * erfc(Alpha*r)/r within CutOffCoul  (what RASPA2 tabulates)     //
//     E_recip = sum_k 2*factor(k)*exp(-k^2/4a^2)/k^2 * Re[S_frame(k) * conj(e^{ik.r})]           //
//               (the framework<->probe reciprocal-space cross term RASPA2 adds at run time;      //
//                stored here as an extra column so E_total = E_real + E_recip is the complete,   //
//                alpha-independent Ewald electrostatic energy of the probe)                      //
//                                                                                                //
//   ASCII output mirrors RASPA2 MakeASCIGrid (7 columns "x y z E Fx Fy Fz" in Kelvin, "?" for    //
//   capped points, EnergyOverlapCriteria semantics); a Gaussian .cube (values in Kelvin, capped  //
//   points stored as 2*criteria like RASPA2 MakeGrid) is written for visualization.              //
//################################################################################################//
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <algorithm>

//Block-per-grid-point kernel: threads stride over framework atoms, shared-memory reduction.//
//Writes the VDW energy (internal units) and its gradient dU/dx,y,z for probe type `probeType`.//
__global__ void EnergyGrid_Framework_VDW(Boxsize Box, Atoms* System, ForceField FF, int3 NComps, size_t probeType,
                                         double3 ShiftGrid, double3 DeltaGrid, int3 NPoints,
                                         size_t PointOffset, size_t NPointsInBatch,
                                         double* outE, double3* outGrad)
{
  extern __shared__ double sdata[]; //4 doubles per thread: E, gx, gy, gz//
  if(blockIdx.x >= NPointsInBatch) return;
  const size_t gpoint = blockIdx.x + PointOffset;
  //unpack (i,j,k) with N+1 inclusive planes per axis; flat = (i*(Ny+1) + j)*(Nz+1) + k//
  const size_t nyp = (size_t)NPoints.y + 1;
  const size_t nzp = (size_t)NPoints.z + 1;
  const size_t k  = gpoint % nzp;
  const size_t ij = gpoint / nzp;
  const size_t j  = ij % nyp;
  const size_t i  = ij / nyp;
  const double3 pos = {ShiftGrid.x + (double)i * DeltaGrid.x,
                       ShiftGrid.y + (double)j * DeltaGrid.y,
                       ShiftGrid.z + (double)k * DeltaGrid.z};

  double E = 0.0; double3 G = {0.0, 0.0, 0.0};
  for(size_t comp = 0; comp < NComps.y; comp++) //framework components only//
  {
    const size_t Natom = System[comp].size;
    for(size_t a = threadIdx.x; a < Natom; a += blockDim.x)
    {
      double3 posvec = pos - System[comp].pos[a];
      PBC(posvec, Box.Cell, Box.InverseCell, Box.Cubic);
      const double rr_dot = dot(posvec, posvec);
      if(rr_dot < FF.CutOffVDW)
      {
        const size_t typeB   = System[comp].Type[a];
        const double scaling = System[comp].scale[a]; //probe scale = 1//
        const size_t row     = probeType * FF.size + typeB;
        const double FFarg[5] = {FF.epsilon[row], FF.sigma[row], FF.z[row], FF.shift[row], FF.C10[row]};
        double result[2] = {0.0, 0.0};
        VDW(FFarg, rr_dot, scaling, result, FF.Use1264);
        E += result[0];
        //analytic DF = (1/r)(dU/dr), so gradient dU/dx = DF*dx (RASPA2 potentials.c:10992 for LJ)//
        double DF = 0.0;
        if(FF.Use1264)
        {
          //U = C12/r^12 - C6/r^6 + C10/r^10 + C4/r^4 - shift; FFarg = {C12, C6, C4, shift, C10}//
          const double ri2  = 1.0 / rr_dot;
          const double ri4  = ri2 * ri2;
          const double ri6  = ri4 * ri2;
          const double ri8  = ri4 * ri4;
          const double ri12 = ri6 * ri6;
          const double ri14 = ri12 * ri2;
          DF = scaling * (-12.0 * FFarg[0] * ri14 + 6.0 * FFarg[1] * ri8
                          -10.0 * FFarg[4] * ri12 - 4.0 * FFarg[2] * ri6);
        }
        else
        {
          const double arg2  = FFarg[1] * FFarg[1];
          const double temp  = rr_dot / arg2;
          const double temp3 = temp * temp * temp;
          const double rri3  = 1.0 / (temp3 + 0.5 * (1.0 - scaling) * (1.0 - scaling));
          DF = scaling * 24.0 * FFarg[0] * (rri3 * (1.0 - 2.0 * rri3)) / rr_dot;
        }
        G.x += posvec.x * DF; G.y += posvec.y * DF; G.z += posvec.z * DF;
      }
    }
  }
  sdata[threadIdx.x]                  = E;
  sdata[threadIdx.x +     blockDim.x] = G.x;
  sdata[threadIdx.x + 2 * blockDim.x] = G.y;
  sdata[threadIdx.x + 3 * blockDim.x] = G.z;
  __syncthreads();
  int i_red = blockDim.x / 2;
  while(i_red != 0)
  {
    if(threadIdx.x < i_red)
    {
      sdata[threadIdx.x]                  += sdata[threadIdx.x + i_red];
      sdata[threadIdx.x +     blockDim.x] += sdata[threadIdx.x + i_red +     blockDim.x];
      sdata[threadIdx.x + 2 * blockDim.x] += sdata[threadIdx.x + i_red + 2 * blockDim.x];
      sdata[threadIdx.x + 3 * blockDim.x] += sdata[threadIdx.x + i_red + 3 * blockDim.x];
    }
    __syncthreads();
    i_red /= 2;
  }
  if(threadIdx.x == 0)
  {
    outE[blockIdx.x]    = sdata[0];
    outGrad[blockIdx.x] = {sdata[blockDim.x], sdata[2 * blockDim.x], sdata[3 * blockDim.x]};
  }
}

//Real-space (erfc-screened) Ewald part for a UNIT (+1e) probe charge, plus the smallest//
//probe-framework distance (RASPA2 caps the Coulomb grid when smallest_r < 1 Angstrom).//
__global__ void EnergyGrid_Framework_CoulReal(Boxsize Box, Atoms* System, ForceField FF, int3 NComps,
                                              double3 ShiftGrid, double3 DeltaGrid, int3 NPoints,
                                              size_t PointOffset, size_t NPointsInBatch,
                                              double* outE, double* outMinR)
{
  extern __shared__ double sdata[]; //2 doubles per thread: E, minR//
  if(blockIdx.x >= NPointsInBatch) return;
  const size_t gpoint = blockIdx.x + PointOffset;
  const size_t nyp = (size_t)NPoints.y + 1;
  const size_t nzp = (size_t)NPoints.z + 1;
  const size_t k  = gpoint % nzp;
  const size_t ij = gpoint / nzp;
  const size_t j  = ij % nyp;
  const size_t i  = ij / nyp;
  const double3 pos = {ShiftGrid.x + (double)i * DeltaGrid.x,
                       ShiftGrid.y + (double)j * DeltaGrid.y,
                       ShiftGrid.z + (double)k * DeltaGrid.z};

  double E = 0.0; double minR = 1.0e30;
  for(size_t comp = 0; comp < NComps.y; comp++)
  {
    const size_t Natom = System[comp].size;
    for(size_t a = threadIdx.x; a < Natom; a += blockDim.x)
    {
      double3 posvec = pos - System[comp].pos[a];
      PBC(posvec, Box.Cell, Box.InverseCell, Box.Cubic);
      const double rr_dot = dot(posvec, posvec);
      if(rr_dot < FF.CutOffCoul)
      {
        const double r = std::sqrt(rr_dot);
        if(r < minR) minR = r;
        double resultCoul[2] = {0.0, 0.0};
        CoulombReal(1.0, System[comp].charge[a], r, System[comp].scaleCoul[a], resultCoul, Box.Prefactor, Box.Alpha);
        E += resultCoul[0];
      }
    }
  }
  sdata[threadIdx.x]              = E;
  sdata[threadIdx.x + blockDim.x] = minR;
  __syncthreads();
  int i_red = blockDim.x / 2;
  while(i_red != 0)
  {
    if(threadIdx.x < i_red)
    {
      sdata[threadIdx.x] += sdata[threadIdx.x + i_red];
      if(sdata[threadIdx.x + i_red + blockDim.x] < sdata[threadIdx.x + blockDim.x])
        sdata[threadIdx.x + blockDim.x] = sdata[threadIdx.x + i_red + blockDim.x];
    }
    __syncthreads();
    i_red /= 2;
  }
  if(threadIdx.x == 0)
  {
    outE[blockIdx.x]    = sdata[0];
    outMinR[blockIdx.x] = sdata[blockDim.x];
  }
}

//Reciprocal-space framework<->probe cross term for a UNIT (+1e) probe at each grid point.//
//Same k-vector packing, gating and prefactors as TotalFourierEwald_CalculateEnergy          //
//(Ewald_Energy_Functions.h): kx in [0,kmax.x], ky/kz in [-kmax,+kmax], factor doubled for   //
//kx>0, gate (ksqr>1e-10 && ksqr<ReciprocalCutOff) with the LAMMPS-Ewald ksqr override.      //
__global__ void EnergyGrid_Framework_Fourier(Boxsize Box, Complex* FrameworkEik,
                                             double3 ShiftGrid, double3 DeltaGrid, int3 NPoints,
                                             size_t PointOffset, size_t NPointsInBatch, size_t kpoints,
                                             double* outE)
{
  extern __shared__ double sdata[]; //1 double per thread//
  if(blockIdx.x >= NPointsInBatch) return;
  const size_t gpoint = blockIdx.x + PointOffset;
  const size_t nyp = (size_t)NPoints.y + 1;
  const size_t nzp = (size_t)NPoints.z + 1;
  const size_t k  = gpoint % nzp;
  const size_t ij = gpoint / nzp;
  const size_t j  = ij % nyp;
  const size_t i  = ij / nyp;
  const double3 pos = {ShiftGrid.x + (double)i * DeltaGrid.x,
                       ShiftGrid.y + (double)j * DeltaGrid.y,
                       ShiftGrid.z + (double)k * DeltaGrid.z};

  const double alpha = Box.Alpha; const double alpha_squared = alpha * alpha;
  const double prefactor = Box.Prefactor * (2.0 * M_PI / Box.Volume);
  const size_t ky_max = Box.kmax.y;
  const size_t kz_max = Box.kmax.z;
  const double3 ax = {Box.InverseCell[0], Box.InverseCell[3], Box.InverseCell[6]};
  const double3 ay = {Box.InverseCell[1], Box.InverseCell[4], Box.InverseCell[7]};
  const double3 az = {Box.InverseCell[2], Box.InverseCell[5], Box.InverseCell[8]};

  double E = 0.0;
  for(size_t kxyz = threadIdx.x; kxyz < kpoints; kxyz += blockDim.x)
  {
    int kz = kxyz%(2 * kz_max + 1) - kz_max;
    int kxy= kxyz/(2 * kz_max + 1);
    int kx = kxy /(2 * ky_max + 1);
    int ky = kxy %(2 * ky_max + 1) - ky_max;
    double ksqr = static_cast<double>(kx * kx + ky * ky + kz * kz);

    double3 kvec_x = ax * 2.0 * M_PI * (double) kx;
    double3 kvec_y = ay * 2.0 * M_PI * (double) ky;
    double3 kvec_z = az * 2.0 * M_PI * (double) kz;
    const double factor = (kx == 0) ? (1.0 * prefactor) : (2.0 * prefactor);
    double3 tempkvec = kvec_x + kvec_y + kvec_z;
    const double rksq = dot(tempkvec, tempkvec);

    if(Box.UseLAMMPSEwald) //Overwrite ksqr if we use the LAMMPS Setup for Ewald//
    {
      const double lx = Box.Cell[0];
      const double ly = Box.Cell[4];
      const double lz = Box.Cell[8];
      const double xy = Box.Cell[3];
      const double xz = Box.Cell[6];
      const double yz = Box.Cell[7];
      const double ux = 2*M_PI/lx;
      const double uy = 2*M_PI*(-xy)/lx/ly;
      const double uz = 2*M_PI*(xy*yz - ly*xz)/lx/ly/lz;
      const double vy = 2*M_PI/ly;
      const double vz = 2*M_PI*(-yz)/ly/lz;
      const double wz = 2*M_PI/lz;
      const double kvecx = kx*ux;
      const double kvecy = kx*uy + ky*vy;
      const double kvecz = kx*uz + ky*vz + kz*wz;
      ksqr  = kvecx*kvecx + kvecy*kvecy + kvecz*kvecz;
    }

    if((ksqr > 1e-10) && (ksqr < Box.ReciprocalCutOff))
    {
      const double temp  = factor * std::exp((-0.25 / alpha_squared) * rksq) / rksq;
      const double phase = dot(tempkvec, pos); //= 2*pi*(kx*sx + ky*sy + kz*sz), matches eik convention//
      const double cosp  = std::cos(phase);
      const double sinp  = std::sin(phase);
      //probe structure factor e^{+ik.r}, charge +1; cross energy = 2*temp*Re[S_frame * conj(e_probe)]//
      E += temp * 2.0 * (FrameworkEik[kxyz].real * cosp + FrameworkEik[kxyz].imag * sinp);
    }
  }
  sdata[threadIdx.x] = E;
  __syncthreads();
  int i_red = blockDim.x / 2;
  while(i_red != 0)
  {
    if(threadIdx.x < i_red) sdata[threadIdx.x] += sdata[threadIdx.x + i_red];
    __syncthreads();
    i_red /= 2;
  }
  if(threadIdx.x == 0) outE[blockIdx.x] = sdata[0];
}

//RASPA2 grids.c:487-498 dimensioning: truncate, bump to odd, Delta = Size/N (N+1 inclusive planes).//
static void EnergyGrid_Dimension(double size, double spacing, int& N, double& delta)
{
  N = (int)(size / spacing);
  if(N % 2 == 0) N++;
  if(N < 1) N = 1;
  delta = size / (double)N;
}

//Gaussian .cube writer for one scalar grid (values in Kelvin). The grid is a rectangular//
//Cartesian lattice (RASPA2 enclosing box), so voxel vectors are diagonal = Delta.        //
static void EnergyGrid_WriteCube(const std::string& filename, const std::string& title, const std::string& subtitle,
                                 int3 NPoints, double3 ShiftGrid, double3 DeltaGrid, const std::vector<double>& E_Kelvin)
{
  const double ANG_TO_BOHR = 1.8897259885789;
  std::ofstream f(filename, std::ios::out);
  f << title << "\n" << subtitle << "\n";
  f << std::fixed << std::setprecision(6);
  f << "    1    " << ShiftGrid.x * ANG_TO_BOHR << "    " << ShiftGrid.y * ANG_TO_BOHR << "    " << ShiftGrid.z * ANG_TO_BOHR << "\n";
  f << std::scientific << std::setprecision(6);
  f << (NPoints.x + 1) << " " << DeltaGrid.x * ANG_TO_BOHR << " 0.0 0.0\n";
  f << (NPoints.y + 1) << " 0.0 " << DeltaGrid.y * ANG_TO_BOHR << " 0.0\n";
  f << (NPoints.z + 1) << " 0.0 0.0 " << DeltaGrid.z * ANG_TO_BOHR << "\n";
  f << "    1    1.000000    0.000000    0.000000    0.000000\n"; //marker atom at grid origin//
  const size_t nyp = (size_t)NPoints.y + 1;
  const size_t nzp = (size_t)NPoints.z + 1;
  for(int i = 0; i <= NPoints.x; i++)
    for(int j = 0; j <= NPoints.y; j++)
    {
      int col = 0;
      for(int k = 0; k <= NPoints.z; k++)
      {
        f << " " << std::setw(13) << E_Kelvin[((size_t)i * nyp + (size_t)j) * nzp + (size_t)k];
        if(++col % 6 == 0) f << "\n";
      }
      if(col % 6 != 0) f << "\n";
    }
  f.close();
}

//Host driver: called once per system from main.cpp, right after the INITIAL energy check//
//(box holds only the framework; Ewald framework structure factors are on the device).   //
void Compute_EnergyGrid(Variables& Vars, size_t systemId)
{
  Components&  SystemComponents = Vars.SystemComponents[systemId];
  Simulations& Sims             = Vars.Sims[systemId];
  ForceField&  FF               = Vars.device_FF; //device pointers; scalars identical to host copy//
  Boxsize&     HostBox          = Vars.Box[systemId];
  FILE*        OUT              = SystemComponents.OUTPUT;
  const double ENERGY_TO_KELVIN = Vars.Constants.energy_to_kelvin;
  const double CAP              = SystemComponents.EnergyGridOverlapCriteria; //internal units, RASPA2 EnergyOverlapCriteria parity//

  fprintf(OUT, "\n================= FRAMEWORK ENERGY GRID (RASPA2 MakeGrid parity) =================\n");

  //--- Enclosing box of ONE unit cell (RASPA2 grids.c:462-485). Cell rows are the SUPERCELL a,b,c. ---//
  int3 NUC = SystemComponents.NumberofUnitCells;
  if(NUC.x < 1) NUC.x = 1; if(NUC.y < 1) NUC.y = 1; if(NUC.z < 1) NUC.z = 1;
  const double* C = HostBox.Cell;
  const double UC[9] = {C[0] / NUC.x, C[1] / NUC.x, C[2] / NUC.x,   //unit-cell a-vector//
                        C[3] / NUC.y, C[4] / NUC.y, C[5] / NUC.y,   //unit-cell b-vector//
                        C[6] / NUC.z, C[7] / NUC.z, C[8] / NUC.z};  //unit-cell c-vector//
  double3 SizeGrid  = {0.0, 0.0, 0.0};
  double3 ShiftGrid = {0.0, 0.0, 0.0};
  for(int v = 0; v < 3; v++)
  {
    SizeGrid.x += std::fabs(UC[v * 3 + 0]); if(UC[v * 3 + 0] < 0.0) ShiftGrid.x += UC[v * 3 + 0];
    SizeGrid.y += std::fabs(UC[v * 3 + 1]); if(UC[v * 3 + 1] < 0.0) ShiftGrid.y += UC[v * 3 + 1];
    SizeGrid.z += std::fabs(UC[v * 3 + 2]); if(UC[v * 3 + 2] < 0.0) ShiftGrid.z += UC[v * 3 + 2];
  }

  //--- Cutoff sanity check (RASPA2 grids.c:443): perpendicular widths of the SUPERCELL vs CutOffVDW ---//
  {
    const double3 av = {C[0], C[1], C[2]}, bv = {C[3], C[4], C[5]}, cv = {C[6], C[7], C[8]};
    const double3 bxc = {bv.y * cv.z - bv.z * cv.y, bv.z * cv.x - bv.x * cv.z, bv.x * cv.y - bv.y * cv.x};
    const double3 cxa = {cv.y * av.z - cv.z * av.y, cv.z * av.x - cv.x * av.z, cv.x * av.y - cv.y * av.x};
    const double3 axb = {av.y * bv.z - av.z * bv.y, av.z * bv.x - av.x * bv.z, av.x * bv.y - av.y * bv.x};
    const double V = std::fabs(HostBox.Volume);
    const double wa = V / std::sqrt(dot(bxc, bxc)), wb = V / std::sqrt(dot(cxa, cxa)), wc = V / std::sqrt(dot(axb, axb));
    const double minwidth = std::min(std::min(wa, wb), wc);
    if(minwidth < 2.0 * std::sqrt(FF.CutOffVDW)) //FF.CutOffVDW is stored squared//
      fprintf(OUT, "WARNING: EnergyGrid: smallest perpendicular boxlength (%f) < 2*CutOffVDW (%f); minimum-image energies will differ from RASPA2 run with more unit cells!\n",
              minwidth, 2.0 * std::sqrt(FF.CutOffVDW));
  }

  //--- Grid dimensioning (RASPA2 grids.c:487-498 / 604-615) ---//
  int3 NV; double3 DV;
  EnergyGrid_Dimension(SizeGrid.x, SystemComponents.EnergyGridSpacingVDW, NV.x, DV.x);
  EnergyGrid_Dimension(SizeGrid.y, SystemComponents.EnergyGridSpacingVDW, NV.y, DV.y);
  EnergyGrid_Dimension(SizeGrid.z, SystemComponents.EnergyGridSpacingVDW, NV.z, DV.z);
  int3 NC; double3 DC;
  EnergyGrid_Dimension(SizeGrid.x, SystemComponents.EnergyGridSpacingCoulomb, NC.x, DC.x);
  EnergyGrid_Dimension(SizeGrid.y, SystemComponents.EnergyGridSpacingCoulomb, NC.y, DC.y);
  EnergyGrid_Dimension(SizeGrid.z, SystemComponents.EnergyGridSpacingCoulomb, NC.z, DC.z);
  fprintf(OUT, "SizeGrid: %g %g %g, ShiftGrid: %g %g %g (one unit cell; %d x %d x %d cells in the supercell)\n",
          SizeGrid.x, SizeGrid.y, SizeGrid.z, ShiftGrid.x, ShiftGrid.y, ShiftGrid.z, NUC.x, NUC.y, NUC.z);
  fprintf(OUT, "VDW grid points: %d x %d x %d (odd, N+1 planes inclusive), Coulomb grid points: %d x %d x %d\n",
          NV.x, NV.y, NV.z, NC.x, NC.y, NC.z);

  //--- Resolve probe pseudo-atom names (RASPA2 GridTypes) against pseudo_atoms.def ---//
  std::vector<std::pair<std::string, size_t>> Probes;
  for(size_t n = 0; n < SystemComponents.EnergyGridTypes.size(); n++)
  {
    const std::string& want = SystemComponents.EnergyGridTypes[n];
    bool found = false;
    for(size_t t = 0; t < SystemComponents.PseudoAtoms.Name.size(); t++)
      if(SystemComponents.PseudoAtoms.Name[t] == want) { Probes.push_back({want, t}); found = true; break; }
    if(!found)
      fprintf(OUT, "WARNING: EnergyGrid: GridTypes name [%s] not found in pseudo_atoms.def, skipping this grid!\n", want.c_str());
  }
  if(Probes.empty())
    fprintf(OUT, "EnergyGrid: no valid GridTypes given: skipping VDW grids (Coulomb grid still made if charges are on)\n");

  std::string dirname = "EnergyGrid/System_" + std::to_string(systemId) + "/";
  std::filesystem::path cwd = std::filesystem::current_path();
  std::filesystem::create_directories(cwd / dirname);

  const size_t Nthread  = 128;
  const size_t MaxBatch = (size_t)1 << 21; //grid points per kernel launch (bounds device memory)//

  //================================ VDW grids (one per probe type) ================================//
  const size_t NPointsVDW = ((size_t)NV.x + 1) * ((size_t)NV.y + 1) * ((size_t)NV.z + 1);
  if(!Probes.empty())
  {
    double*  d_E;    cudaMalloc(&d_E,    std::min(MaxBatch, NPointsVDW) * sizeof(double));
    double3* d_Grad; cudaMalloc(&d_Grad, std::min(MaxBatch, NPointsVDW) * sizeof(double3));
    for(size_t p = 0; p < Probes.size(); p++)
    {
      const double start = omp_get_wtime();
      std::vector<double>  E(NPointsVDW);
      std::vector<double3> Grad(NPointsVDW);
      for(size_t offset = 0; offset < NPointsVDW; offset += MaxBatch)
      {
        const size_t batch = std::min(MaxBatch, NPointsVDW - offset);
        EnergyGrid_Framework_VDW<<<batch, Nthread, 4 * Nthread * sizeof(double)>>>(Sims.Box, Sims.d_a, FF, SystemComponents.NComponents, Probes[p].second, ShiftGrid, DV, NV, offset, batch, d_E, d_Grad);
        checkCUDAErrorVDW("error in EnergyGrid_Framework_VDW kernel");
        cudaMemcpy(E.data()    + offset, d_E,    batch * sizeof(double),  cudaMemcpyDeviceToHost);
        cudaMemcpy(Grad.data() + offset, d_Grad, batch * sizeof(double3), cudaMemcpyDeviceToHost);
      }
      //ASCII, RASPA2 MakeASCIGrid parity: "x y z E Fx Fy Fz" (Kelvin, force = -gradient), "?" if E >= criteria//
      const std::string base = dirname + "EnergyGrid_VDW_" + Probes[p].first;
      FILE* fgrid = fopen((cwd / (base + ".grid")).c_str(), "w");
      if(fgrid == nullptr)
      {
        fprintf(OUT, "WARNING: EnergyGrid: could not open %s.grid for writing, skipping this grid\n", base.c_str());
        continue;
      }
      std::vector<double> E_K(NPointsVDW); //for the .cube: capped points stored as 2*criteria (RASPA2 MakeGrid parity)//
      size_t ncapped = 0;
      size_t flat = 0;
      for(int i = 0; i <= NV.x; i++)
        for(int j = 0; j <= NV.y; j++)
          for(int k = 0; k <= NV.z; k++, flat++)
          {
            const double px = ShiftGrid.x + (double)i * DV.x;
            const double py = ShiftGrid.y + (double)j * DV.y;
            const double pz = ShiftGrid.z + (double)k * DV.z;
            if(E[flat] < CAP)
            {
              fprintf(fgrid, "%g %g %g %g %g %g %g\n", px, py, pz, E[flat] * ENERGY_TO_KELVIN,
                      -Grad[flat].x * ENERGY_TO_KELVIN, -Grad[flat].y * ENERGY_TO_KELVIN, -Grad[flat].z * ENERGY_TO_KELVIN);
              E_K[flat] = E[flat] * ENERGY_TO_KELVIN;
            }
            else
            {
              fprintf(fgrid, "%g %g %g %s %s %s %s\n", px, py, pz, "?", "?", "?", "?");
              E_K[flat] = 2.0 * CAP * ENERGY_TO_KELVIN;
              ncapped++;
            }
          }
      fclose(fgrid);
      EnergyGrid_WriteCube((cwd / (base + ".cube")).string(),
                           "gRASPA framework VDW energy grid (RASPA2 MakeGrid parity), values in Kelvin",
                           "Probe pseudo-atom " + Probes[p].first + "; capped points stored as 2*EnergyOverlapCriteria",
                           NV, ShiftGrid, DV, E_K);
      fprintf(OUT, "EnergyGrid: VDW grid [%s] (%zu points, %zu capped) written to %s.grid/.cube, took %.5f secs\n",
              Probes[p].first.c_str(), NPointsVDW, ncapped, base.c_str(), omp_get_wtime() - start);
    }
    cudaFree(d_E); cudaFree(d_Grad);
  }

  //====================== Coulomb grid (unit +1e probe, Ewald real + reciprocal) ======================//
  if(!FF.noCharges)
  {
    const size_t NPointsCoul = ((size_t)NC.x + 1) * ((size_t)NC.y + 1) * ((size_t)NC.z + 1);
    const size_t kpoints = ((size_t)Sims.Box.kmax.x + 1) * (2 * (size_t)Sims.Box.kmax.y + 1) * (2 * (size_t)Sims.Box.kmax.z + 1);
    const bool HaveEik = (Sims.Box.FrameworkEik != nullptr) && (SystemComponents.FrameworkEik.size() > 0);
    if(!HaveEik)
      fprintf(OUT, "WARNING: EnergyGrid: framework structure factors unavailable, reciprocal column will be zero!\n");

    const double start = omp_get_wtime();
    std::vector<double> Ereal(NPointsCoul), Erecip(NPointsCoul, 0.0), MinR(NPointsCoul);
    double* d_E;    cudaMalloc(&d_E,    std::min(MaxBatch, NPointsCoul) * sizeof(double));
    double* d_MinR; cudaMalloc(&d_MinR, std::min(MaxBatch, NPointsCoul) * sizeof(double));
    double* d_Four; cudaMalloc(&d_Four, std::min(MaxBatch, NPointsCoul) * sizeof(double));
    for(size_t offset = 0; offset < NPointsCoul; offset += MaxBatch)
    {
      const size_t batch = std::min(MaxBatch, NPointsCoul - offset);
      EnergyGrid_Framework_CoulReal<<<batch, Nthread, 2 * Nthread * sizeof(double)>>>(Sims.Box, Sims.d_a, FF, SystemComponents.NComponents, ShiftGrid, DC, NC, offset, batch, d_E, d_MinR);
      checkCUDAErrorVDW("error in EnergyGrid_Framework_CoulReal kernel");
      cudaMemcpy(Ereal.data() + offset, d_E,    batch * sizeof(double), cudaMemcpyDeviceToHost);
      cudaMemcpy(MinR.data()  + offset, d_MinR, batch * sizeof(double), cudaMemcpyDeviceToHost);
      if(HaveEik)
      {
        EnergyGrid_Framework_Fourier<<<batch, Nthread, Nthread * sizeof(double)>>>(Sims.Box, Sims.Box.FrameworkEik, ShiftGrid, DC, NC, offset, batch, kpoints, d_Four);
        checkCUDAErrorVDW("error in EnergyGrid_Framework_Fourier kernel");
        cudaMemcpy(Erecip.data() + offset, d_Four, batch * sizeof(double), cudaMemcpyDeviceToHost);
      }
    }
    cudaFree(d_E); cudaFree(d_MinR); cudaFree(d_Four);

    //ASCII: "x y z E_total E_real E_recip" (Kelvin, unit +1e probe).                              //
    //E_real is exactly what RASPA2 MakeGrid tabulates (CalculateDerivativesAtPositionReal);       //
    //cap rule is RASPA2's (E_real > criteria OR smallest_r < 1 Angstrom -> "?").                  //
    const std::string base = dirname + "EnergyGrid_Coulomb_Ewald";
    FILE* fgrid = fopen((cwd / (base + ".grid")).c_str(), "w");
    if(fgrid == nullptr)
      fprintf(OUT, "WARNING: EnergyGrid: could not open %s.grid for writing, only the .cube will be produced\n", base.c_str());
    std::vector<double> E_K(NPointsCoul);
    size_t ncapped = 0;
    size_t flat = 0;
    for(int i = 0; i <= NC.x; i++)
      for(int j = 0; j <= NC.y; j++)
        for(int k = 0; k <= NC.z; k++, flat++)
        {
          const double px = ShiftGrid.x + (double)i * DC.x;
          const double py = ShiftGrid.y + (double)j * DC.y;
          const double pz = ShiftGrid.z + (double)k * DC.z;
          if(Ereal[flat] > CAP || MinR[flat] < 1.0)
          {
            if(fgrid) fprintf(fgrid, "%g %g %g %s %s %s\n", px, py, pz, "?", "?", "?");
            E_K[flat] = 2.0 * CAP * ENERGY_TO_KELVIN;
            ncapped++;
          }
          else
          {
            const double Etot = Ereal[flat] + Erecip[flat];
            if(fgrid) fprintf(fgrid, "%g %g %g %g %g %g\n", px, py, pz, Etot * ENERGY_TO_KELVIN,
                    Ereal[flat] * ENERGY_TO_KELVIN, Erecip[flat] * ENERGY_TO_KELVIN);
            E_K[flat] = Etot * ENERGY_TO_KELVIN;
          }
        }
    if(fgrid) fclose(fgrid);
    EnergyGrid_WriteCube((cwd / (base + ".cube")).string(),
                         "gRASPA framework Coulomb (Ewald real+reciprocal) energy grid for a unit +1e probe, values in Kelvin",
                         "E_total = E_real(erfc) + E_recip(framework structure factors); capped points stored as 2*EnergyOverlapCriteria",
                         NC, ShiftGrid, DC, E_K);
    fprintf(OUT, "EnergyGrid: Coulomb (Ewald) grid (%zu points, %zu capped, %zu k-vectors) written to %s.grid/.cube, took %.5f secs\n",
            NPointsCoul, ncapped, kpoints, base.c_str(), omp_get_wtime() - start);
  }
  else
  {
    fprintf(OUT, "EnergyGrid: system has no charges (noCharges), skipping the Coulomb (Ewald) grid\n");
  }
  fprintf(OUT, "=============== END OF FRAMEWORK ENERGY GRID (RASPA2 MakeGrid parity) ==============\n\n");
}

//################################################################################################//
//  Scan-based ONE-SHOT Widom energy-grid generator  (WidomEnergyGridMethod scan | stratified)    //
//                                                                                                //
//  Produces the SAME Widom insertion-energy grid as the production MC path (same accumulators,   //
//  same unchanged WriteWidomEnergyGrid, same directory / 9-column .grid / 3 .cube format) but    //
//  without Monte-Carlo sampling. Hooked at the Compute_EnergyGrid site in main.cpp: framework-   //
//  only box, FrameworkEik fresh on the device, exclusion constants computed, no adsorbate yet.   //
//                                                                                                //
//   Method 1 (SCAN, "orientation scan"): the anchor (site 0 of the .def, e.g. C of a C-first     //
//     CO2.def) sits exactly at every voxel center; X orientations per point (spherical-Fibonacci  //
//     table rotated by a per-voxel seeded quaternion, or fully random quaternions).              //
//     Stage A: anchor VDW / real / reciprocal-cross / minR / overlap at every center, reused for  //
//     all X orientations (linear host-cross terms only). Stage B: O-site VDW+real (B1), Fourier   //
//     for surviving trials (B2: cross over the non-anchor sites + |dck|^2 self term over ALL      //
//     sites INCLUDING the anchor, which is orientation-carrying and never anchor-separable).      //
//   Method 2 (STRATIFIED): per voxel, X samples = uniform fractional jitter inside the voxel     //
//     (full Cell map, exact binning by construction) x random orientation; all sites evaluated   //
//     per trial (Kernel A) and Fourier for survivors (Kernel B).                                  //
//                                                                                                //
//  Per trial:  E_t = E_vdw + E_real + E_cross + E_self - (ExclusionIntra+ExclusionAtom) + Tail   //
//              E_ewald_t = E_cross + E_self - Exclusion    (== MC's HGEwaldE + GGEwaldE)          //
//              W_t = exp(-beta E_t)                                                              //
//  Wall policy (drop-never-cap): a trial with any site pair VDW > OverlapCriteria or r^2 < 0.01  //
//  (byte-for-byte the Calculate_Multiple_Trial_Energy_VDWReal rule) is a WALL: W = 0, stays in   //
//  the denominator X, excluded from Fourier and from minE, FailedSamples++.                       //
//  Threshold (theta, Kelvin at input): E_t >= theta => W = 0, in the denominator, tallied in      //
//  WidomGridAboveThreshold. Counts[v] += X whenever the voxel has >= 1 NON-WALL trial (censored  //
//  included); count = 0 is reserved for true walls. minE = min over all non-wall trials, EXACTLY  //
//  theta-independent (see the two-pass Fourier below). Global accumulators use every attempt and //
//  accumulate UNTHRESHOLDED W over every trial whose Fourier pass ran.                           //
//  Fourier pre-filter (theta on): a trial is censored WITHOUT its Fourier pass only when a       //
//  RIGOROUS lower bound on E_t is already >= theta: E_t >= E_vdw + E_real [+ anchor recip]       //
//  - (sum|q| over the Fourier-cross sites) * PhiBound - Excl + Tail, with PhiBound = sum_k 2     //
//  temp_k |F_k| (triangle inequality on the cross term; the |dck|^2 self term is >= 0). A second //
//  Fourier pass then evaluates every pre-filtered trial whose bound lies below the voxel's       //
//  exact pass-1 minimum, so minE is the true minimum over all non-wall trials. No heuristic      //
//  margin, no measured bound: false censors are impossible by construction.                     //
//  Determinism: counter-based splitmix64 RNG keyed on (seed, voxel, sample, slot), fixed chunk    //
//  traversal, ordered per-voxel host accumulation => same-seed reruns are bitwise identical.      //
//  With WidomEnergyGridMethod absent or `mc` this code is never entered (surgical-OFF).           //
//################################################################################################//

#define WIDOMSCAN_MAXSITES 8   //rigid guest sites per molecule the kernels stage in shared memory (CO2 = 3)//

//---- Stateless RNG: splitmix64 (Steele/Lea/Flood 2014) ----//
static inline __host__ __device__ unsigned long long WidomScan_splitmix64(unsigned long long x)
{
  x += 0x9E3779B97F4A7C15ull;
  unsigned long long z = x;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  return z ^ (z >> 31);
}
//Uniform double in [0,1) keyed on (seed, voxel, sample, slot): reproducible independent of batching,//
//never touches the shared RandomNumber stream. 53 random mantissa bits.                             //
static inline __host__ __device__ double WidomScan_Uniform(unsigned long long seed, unsigned long long voxel, unsigned long long sample, unsigned long long slot)
{
  unsigned long long h = WidomScan_splitmix64(seed ^ (voxel  * 0x9E3779B97F4A7C15ull));
  h = WidomScan_splitmix64(h ^ (sample * 0xBF58476D1CE4E5B9ull));
  h = WidomScan_splitmix64(h ^ (slot   * 0x94D049BB133111EBull));
  return (double)(h >> 11) * (1.0 / 9007199254740992.0);
}

//---- Uniform random rotation from 3 uniforms: VERBATIM copy of Rotate_Quaternions (mc_utilities.h,   ----//
//---- Kuffner 2004 / Shoemake mapping), which is static __device__ there and not visible in this TU. ----//
static inline __host__ __device__ void WidomScan_RotateQuaternion(double3& Vec, double3 RANDOM)
{
  const double u = RANDOM.x;
  const double v = RANDOM.y;
  const double w = RANDOM.z;
  const double pi=3.14159265358979323846;
  const double q0 = sqrt(1-u) * std::sin(2*pi*v);
  const double q1 = sqrt(1-u) * std::cos(2*pi*v);
  const double q2 = sqrt(u)   * std::sin(2*pi*w);
  const double q3 = sqrt(u)   * std::cos(2*pi*w);

  double rot[3*3];
  const double a01=q0*q1; const double a02=q0*q2; const double a03=q0*q3;
  const double a11=q1*q1; const double a12=q1*q2; const double a13=q1*q3;
  const double a22=q2*q2; const double a23=q2*q3; const double a33=q3*q3;

  rot[0]=1.0-2.0*(a22+a33);
  rot[1]=2.0*(a12-a03);
  rot[2]=2.0*(a13+a02);
  rot[3]=2.0*(a12+a03);
  rot[4]=1.0-2.0*(a11+a33);
  rot[5]=2.0*(a23-a01);
  rot[6]=2.0*(a13-a02);
  rot[7]=2.0*(a23+a01);
  rot[8]=1.0-2.0*(a11+a22);
  const double r=Vec.x*rot[0*3+0] + Vec.y*rot[0*3+1] + Vec.z*rot[0*3+2];
  const double s=Vec.x*rot[1*3+0] + Vec.y*rot[1*3+1] + Vec.z*rot[1*3+2];
  const double c=Vec.x*rot[2*3+0] + Vec.y*rot[2*3+1] + Vec.z*rot[2*3+2];
  Vec={r, s, c};
}

//Everything a kernel needs to regenerate any trial (voxel, sample) deterministically. Passed by value.//
struct WidomScanParams
{
  int      method;          //SCAN | STRATIFIED
  int      scheme;          //FIBONACCI | RANDOM_ORIENTATION (STRATIFIED is always RANDOM_ORIENTATION)
  unsigned long long seed;
  size_t   X;               //trials per voxel
  int      nx, ny, nz;
  size_t   Nsites;          //rigid sites in the guest (<= WIDOMSCAN_MAXSITES)
  size_t   firstSite;       //VDW/real trial kernel evaluates sites [firstSite, Nsites): 1 for SCAN (anchor reused from Stage A), 0 for STRATIFIED
  size_t   crossFirstSite;  //Fourier cross term over sites [crossFirstSite, Nsites); the |dck|^2 self term ALWAYS uses all sites
  double3* sitevec;         //[Nsites] rigid-body vectors pos[a]-pos[0] from the .def (device)
  double*  proj;            //[Nsites] (pos[a]-pos[0]).u for linear molecules (fibonacci path) (device)
  double*  q;               //[Nsites] site charges (device)
  size_t*  type;            //[Nsites] pseudo-atom types (device)
  double3* fib;             //[X] spherical-Fibonacci unit directions (device; fibonacci path only)
};

//Trial generator: anchor + rotated rigid-body site vectors for trial (voxel, sample).                     //
//SCAN: anchor = voxel center via the FULL Cell matrix (same expression as the writer, WidomGrid_VoxelCenter);//
//      fibonacci: dir = R(seed,voxel) * fib[sample], site_a = anchor + proj_a * dir (linear molecules);      //
//      random: site_a = anchor + R(seed,voxel,sample) * sitevec_a.                                            //
//STRATIFIED: anchor = Cell * ((ix+u0)/nx, (iy+u1)/ny, (iz+u2)/nz), u = uniforms (voxel,sample, slots 0-2)   //
//      (uniform fractional jitter == uniform Cartesian jitter for any triclinic cell, constant Jacobian;      //
//      tiles exactly the writer's [i/n,(i+1)/n) voxels); orientation R(seed,voxel,sample) from slots 3-5.    //
static inline __host__ __device__ void WidomScan_TrialSites(const WidomScanParams& P, const double* Cell, size_t voxel, size_t sample, double3* sp)
{
  const int iz = (int)(voxel % (size_t)P.nz);
  const size_t ixy = voxel / (size_t)P.nz;
  const int iy = (int)(ixy % (size_t)P.ny);
  const int ix = (int)(ixy / (size_t)P.ny);
  double3 anchor;
  if(P.method == STRATIFIED)
  {
    const double fx = ((double)ix + WidomScan_Uniform(P.seed, voxel, sample, 0)) / (double)P.nx;
    const double fy = ((double)iy + WidomScan_Uniform(P.seed, voxel, sample, 1)) / (double)P.ny;
    const double fz = ((double)iz + WidomScan_Uniform(P.seed, voxel, sample, 2)) / (double)P.nz;
    anchor.x = Cell[0]*fx + Cell[3]*fy + Cell[6]*fz;
    anchor.y = Cell[1]*fx + Cell[4]*fy + Cell[7]*fz;
    anchor.z = Cell[2]*fx + Cell[5]*fy + Cell[8]*fz;
  }
  else
  {
    anchor = WidomGrid_VoxelCenter(Cell, P.nx, P.ny, P.nz, ix, iy, iz);
  }
  sp[0] = anchor;
  if(P.Nsites == 1) return;
  if(P.method == SCAN && P.scheme == FIBONACCI)
  {
    double3 dir = P.fib[sample];
    const double3 R = {WidomScan_Uniform(P.seed, voxel, 0, 0), WidomScan_Uniform(P.seed, voxel, 0, 1), WidomScan_Uniform(P.seed, voxel, 0, 2)}; //per-voxel rotation//
    WidomScan_RotateQuaternion(dir, R);
    for(size_t a = 1; a < P.Nsites; a++) sp[a] = anchor + dir * P.proj[a];
  }
  else
  {
    const unsigned long long s0 = (P.method == STRATIFIED) ? 3ull : 0ull;
    const double3 R = {WidomScan_Uniform(P.seed, voxel, sample, s0), WidomScan_Uniform(P.seed, voxel, sample, s0 + 1), WidomScan_Uniform(P.seed, voxel, sample, s0 + 2)};
    for(size_t a = 1; a < P.Nsites; a++)
    {
      double3 v = P.sitevec[a];
      WidomScan_RotateQuaternion(v, R);
      sp[a] = anchor + v;
    }
  }
}

//Emit the sites of one trial to global memory (self-calibration staging; the device arithmetic is the//
//same code path the trial kernels run, so the staged reference is exactly the configuration they see).//
__global__ void WidomScan_EmitSites(WidomScanParams P, Boxsize Box, size_t voxel, size_t sample, double3* out)
{
  if(threadIdx.x == 0 && blockIdx.x == 0)
  {
    double3 sp[WIDOMSCAN_MAXSITES];
    WidomScan_TrialSites(P, Box.Cell, voxel, sample, sp);
    for(size_t a = 0; a < P.Nsites; a++) out[a] = sp[a];
  }
}

//Point pass: one block per point, threads stride over framework atoms. For a probe of type `probeType`//
//and charge `probeCharge` at each point: VDW (internal units), real-space Coulomb, min distance to any  //
//framework atom (within CutOffVDW) and the trial-level overlap flag with EXACTLY the production rule    //
//(VDW_Coulomb.cu Calculate_Multiple_Trial_Energy_VDWReal: VDW > OverlapCriteria or rr_dot < 0.01).     //
//Used for Stage A (anchor at every voxel center) and the reference-configuration search. Framework    //
//components only (NComps.y), which is the whole box at the hook.                                       //
__global__ void WidomScan_PointPass(Boxsize Box, Atoms* System, ForceField FF, int3 NComps, size_t probeType, double probeCharge,
                                    const double3* pts, size_t npts, double* outVDW, double* outReal, double* outMinR, int* outFlag)
{
  //NO static __shared__ variables next to the extern array (nvc++ placed a static flag on top of sdata[0]): the//
  //overlap flag travels as a 4th reduction slot instead.                                                        //
  extern __shared__ double sdata[]; //4 doubles per thread: vdw, real, minR, flag//
  if(blockIdx.x >= npts) return;
  const double3 pos = pts[blockIdx.x];
  double Evdw = 0.0, Ereal = 0.0, minR = 1.0e30; bool flag = false;
  for(size_t comp = 0; comp < (size_t)NComps.y; comp++)
  {
    const Atoms Component = System[comp];
    const size_t Natom = Component.size;
    for(size_t a = threadIdx.x; a < Natom; a += blockDim.x)
    {
      const double scaleA = Component.scale[a];
      const double chargeA = Component.charge[a];
      const double scalingCoulombA = Component.scaleCoul[a];
      const size_t typeA = Component.Type[a];
      double3 posvec = Component.pos[a] - pos;
      PBC(posvec, Box.Cell, Box.InverseCell, Box.Cubic);
      const double rr_dot = dot(posvec, posvec);
      if(rr_dot < FF.CutOffVDW)
      {
        double result[2] = {0.0, 0.0};
        const double scaling = scaleA * 1.0;
        const size_t row = typeA*FF.size+probeType;
        const double FFarg[5] = {FF.epsilon[row], FF.sigma[row], FF.z[row], FF.shift[row], FF.C10[row]};
        VDW(FFarg, rr_dot, scaling, result, FF.Use1264);
        if(result[0] > FF.OverlapCriteria){ flag = true; }
        if(rr_dot < 0.01) { flag = true; } //DistanceCheck//
        Evdw += result[0];
        const double r = sqrt(rr_dot);
        if(r < minR) minR = r;
      }
      if (!FF.noCharges && rr_dot < FF.CutOffCoul)
      {
        const double r = sqrt(rr_dot);
        const double scalingCoul = scalingCoulombA * 1.0;
        double resultCoul[2] = {0.0, 0.0};
        CoulombReal(chargeA, probeCharge, r, scalingCoul, resultCoul, Box.Prefactor, Box.Alpha);
        Ereal += resultCoul[0];
      }
    }
  }
  sdata[threadIdx.x]                  = Evdw;
  sdata[threadIdx.x + blockDim.x]     = Ereal;
  sdata[threadIdx.x + 2 * blockDim.x] = minR;
  sdata[threadIdx.x + 3 * blockDim.x] = flag ? 1.0 : 0.0;
  __syncthreads();
  int i_red = blockDim.x / 2;
  while(i_red != 0)
  {
    if(threadIdx.x < i_red)
    {
      sdata[threadIdx.x]                  += sdata[threadIdx.x + i_red];
      sdata[threadIdx.x + blockDim.x]     += sdata[threadIdx.x + i_red + blockDim.x];
      if(sdata[threadIdx.x + i_red + 2 * blockDim.x] < sdata[threadIdx.x + 2 * blockDim.x])
        sdata[threadIdx.x + 2 * blockDim.x] = sdata[threadIdx.x + i_red + 2 * blockDim.x];
      sdata[threadIdx.x + 3 * blockDim.x] += sdata[threadIdx.x + i_red + 3 * blockDim.x];
    }
    __syncthreads();
    i_red /= 2;
  }
  if(threadIdx.x == 0)
  {
    outVDW[blockIdx.x]  = sdata[0];
    outReal[blockIdx.x] = sdata[blockDim.x];
    outMinR[blockIdx.x] = sdata[2 * blockDim.x];
    outFlag[blockIdx.x] = (sdata[3 * blockDim.x] > 0.0) ? 1 : 0;
  }
}

//Point Fourier pass: framework<->probe reciprocal cross term for a probe of charge `probeCharge` at each//
//point (same k packing, gating, prefactors as Fourier_Ewald_Diff / EnergyGrid_Framework_Fourier), and  //
//the same single-site expression the trial kernel uses, so SCAN's anchor cross + O-site cross composes //
//to STRATIFIED's all-site cross up to summation order.                                                //
__global__ void WidomScan_PointFourier(Boxsize Box, const Complex* FrameworkEik, const double3* pts, size_t npts, size_t kpoints, double probeCharge, double* outE)
{
  extern __shared__ double sdata[];
  if(blockIdx.x >= npts) return;
  const double3 pos = pts[blockIdx.x];
  const double alpha = Box.Alpha; const double alpha_squared = alpha * alpha;
  const double prefactor = Box.Prefactor * (2.0 * M_PI / Box.Volume);
  const size_t ky_max = Box.kmax.y;
  const size_t kz_max = Box.kmax.z;
  const double3 ax = {Box.InverseCell[0], Box.InverseCell[3], Box.InverseCell[6]};
  const double3 ay = {Box.InverseCell[1], Box.InverseCell[4], Box.InverseCell[7]};
  const double3 az = {Box.InverseCell[2], Box.InverseCell[5], Box.InverseCell[8]};
  double E = 0.0;
  for(size_t kxyz = threadIdx.x; kxyz < kpoints; kxyz += blockDim.x)
  {
    int kz = kxyz%(2 * kz_max + 1) - kz_max;
    int kxy= kxyz/(2 * kz_max + 1);
    int kx = kxy /(2 * ky_max + 1);
    int ky = kxy %(2 * ky_max + 1) - ky_max;
    double ksqr = static_cast<double>(kx * kx + ky * ky + kz * kz);
    double3 kvec_x = ax * 2.0 * M_PI * (double) kx;
    double3 kvec_y = ay * 2.0 * M_PI * (double) ky;
    double3 kvec_z = az * 2.0 * M_PI * (double) kz;
    const double factor = (kx == 0) ? (1.0 * prefactor) : (2.0 * prefactor);
    double3 tempkvec = kvec_x + kvec_y + kvec_z;
    const double rksq = dot(tempkvec, tempkvec);
    if(Box.UseLAMMPSEwald) //Overwrite ksqr if we use the LAMMPS Setup for Ewald//
    {
      const double lx = Box.Cell[0]; const double ly = Box.Cell[4]; const double lz = Box.Cell[8];
      const double xy = Box.Cell[3]; const double xz = Box.Cell[6]; const double yz = Box.Cell[7];
      const double ux = 2*M_PI/lx;
      const double uy = 2*M_PI*(-xy)/lx/ly;
      const double uz = 2*M_PI*(xy*yz - ly*xz)/lx/ly/lz;
      const double vy = 2*M_PI/ly;
      const double vz = 2*M_PI*(-yz)/ly/lz;
      const double wz = 2*M_PI/lz;
      const double kvecx = kx*ux;
      const double kvecy = kx*uy + ky*vy;
      const double kvecz = kx*uz + ky*vz + kz*wz;
      ksqr  = kvecx*kvecx + kvecy*kvecy + kvecz*kvecz;
    }
    if((ksqr > 1e-10) && (ksqr < Box.ReciprocalCutOff))
    {
      const double temp  = factor * std::exp((-0.25 / alpha_squared) * rksq) / rksq;
      const double phase = dot(tempkvec, pos);
      const double ckr = probeCharge * std::cos(phase);
      const double cki = probeCharge * std::sin(phase);
      E += temp * 2.0 * (FrameworkEik[kxyz].real * ckr + FrameworkEik[kxyz].imag * cki);
    }
  }
  sdata[threadIdx.x] = E;
  __syncthreads();
  int i_red = blockDim.x / 2;
  while(i_red != 0)
  {
    if(threadIdx.x < i_red) sdata[threadIdx.x] += sdata[threadIdx.x + i_red];
    __syncthreads();
    i_red /= 2;
  }
  if(threadIdx.x == 0) outE[blockIdx.x] = sdata[0];
}

//Rigorous reciprocal-space bound for the Fourier pre-filter: PhiBound = sum_k 2 temp_k |F_k| over EXACTLY the gated//
//k set and prefactors the trial kernel sums. For guest sites with charges q_s the cross term satisfies             //
//|E_cross| = |sum_k 2 temp_k Re(F_k conj(c_k))| <= sum_k 2 temp_k |F_k| |c_k| <= (sum_s |q_s|) * PhiBound, and the  //
//self term sum_k temp_k |c_k|^2 is >= 0; hence E_t >= E_vdw + E_real - (sum_s|q_s|) PhiBound - Excl + Tail always. //
//One block; every thread strides over k; block reduction.                                                          //
__global__ void WidomScan_RecipBound(Boxsize Box, const Complex* FrameworkEik, size_t kpoints, double* out)
{
  extern __shared__ double sdata[];
  const double alpha = Box.Alpha; const double alpha_squared = alpha * alpha;
  const double prefactor = Box.Prefactor * (2.0 * M_PI / Box.Volume);
  const size_t ky_max = Box.kmax.y;
  const size_t kz_max = Box.kmax.z;
  const double3 ax = {Box.InverseCell[0], Box.InverseCell[3], Box.InverseCell[6]};
  const double3 ay = {Box.InverseCell[1], Box.InverseCell[4], Box.InverseCell[7]};
  const double3 az = {Box.InverseCell[2], Box.InverseCell[5], Box.InverseCell[8]};
  double B = 0.0;
  for(size_t kxyz = threadIdx.x; kxyz < kpoints; kxyz += blockDim.x)
  {
    int kz = kxyz%(2 * kz_max + 1) - kz_max;
    int kxy= kxyz/(2 * kz_max + 1);
    int kx = kxy /(2 * ky_max + 1);
    int ky = kxy %(2 * ky_max + 1) - ky_max;
    double ksqr = static_cast<double>(kx * kx + ky * ky + kz * kz);
    double3 kvec_x = ax * 2.0 * M_PI * (double) kx;
    double3 kvec_y = ay * 2.0 * M_PI * (double) ky;
    double3 kvec_z = az * 2.0 * M_PI * (double) kz;
    const double factor = (kx == 0) ? (1.0 * prefactor) : (2.0 * prefactor);
    double3 tempkvec = kvec_x + kvec_y + kvec_z;
    const double rksq = dot(tempkvec, tempkvec);
    if(Box.UseLAMMPSEwald) //Overwrite ksqr if we use the LAMMPS Setup for Ewald//
    {
      const double lx = Box.Cell[0]; const double ly = Box.Cell[4]; const double lz = Box.Cell[8];
      const double xy = Box.Cell[3]; const double xz = Box.Cell[6]; const double yz = Box.Cell[7];
      const double ux = 2*M_PI/lx;
      const double uy = 2*M_PI*(-xy)/lx/ly;
      const double uz = 2*M_PI*(xy*yz - ly*xz)/lx/ly/lz;
      const double vy = 2*M_PI/ly;
      const double vz = 2*M_PI*(-yz)/ly/lz;
      const double wz = 2*M_PI/lz;
      const double kvecx = kx*ux;
      const double kvecy = kx*uy + ky*vy;
      const double kvecz = kx*uz + ky*vz + kz*wz;
      ksqr  = kvecx*kvecx + kvecy*kvecy + kvecz*kvecz;
    }
    if((ksqr > 1e-10) && (ksqr < Box.ReciprocalCutOff))
    {
      const double temp = factor * std::exp((-0.25 / alpha_squared) * rksq) / rksq;
      const double Fr = FrameworkEik[kxyz].real, Fi = FrameworkEik[kxyz].imag;
      B += temp * 2.0 * sqrt(Fr * Fr + Fi * Fi);
    }
  }
  sdata[threadIdx.x] = B;
  __syncthreads();
  int i_red = blockDim.x / 2;
  while(i_red != 0)
  {
    if(threadIdx.x < i_red) sdata[threadIdx.x] += sdata[threadIdx.x + i_red];
    __syncthreads();
    i_red /= 2;
  }
  if(threadIdx.x == 0) out[0] = sdata[0];
}

//Kernel A (B1 for SCAN): one block per trial id; VDW + real over sites [firstSite, Nsites) against all   //
//framework atoms, trial-level overlap flag with the production rule; threads keep computing (no divergent //
//abort). Also emits the anchor position (raw dump / debugging).                                          //
__global__ void WidomScan_TrialVDWReal(Boxsize Box, Atoms* System, ForceField FF, int3 NComps, WidomScanParams P,
                                       const size_t* trialIds, size_t nTrials, double* outVDW, double* outReal, int* outFlag, double3* outAnchor)
{
  //Dynamic shared layout (no static __shared__ next to the extern array, see WidomScan_PointPass):           //
  //[0, 3*blockDim) reduction slots vdw/real/flag, then WIDOMSCAN_MAXSITES double3 site positions.           //
  extern __shared__ double sdata[];
  double3* sp = (double3*)(sdata + 3 * blockDim.x);
  if(blockIdx.x >= nTrials) return;
  const size_t g = trialIds[blockIdx.x];
  const size_t voxel = g / P.X; const size_t sample = g % P.X;
  if(threadIdx.x == 0) { WidomScan_TrialSites(P, Box.Cell, voxel, sample, sp); }
  __syncthreads();
  double Evdw = 0.0, Ereal = 0.0; bool flag = false;
  for(size_t comp = 0; comp < (size_t)NComps.y; comp++)
  {
    const Atoms Component = System[comp];
    const size_t Natom = Component.size;
    for(size_t a = threadIdx.x; a < Natom; a += blockDim.x)
    {
      const double3 fpos = Component.pos[a];
      const double scaleA = Component.scale[a];
      const double chargeA = Component.charge[a];
      const double scalingCoulombA = Component.scaleCoul[a];
      const size_t typeA = Component.Type[a];
      for(size_t s = P.firstSite; s < P.Nsites; s++)
      {
        double3 posvec = fpos - sp[s];
        PBC(posvec, Box.Cell, Box.InverseCell, Box.Cubic);
        const double rr_dot = dot(posvec, posvec);
        if(rr_dot < FF.CutOffVDW)
        {
          double result[2] = {0.0, 0.0};
          const size_t typeB = P.type[s];
          const double scaling = scaleA * 1.0;
          const size_t row = typeA*FF.size+typeB;
          const double FFarg[5] = {FF.epsilon[row], FF.sigma[row], FF.z[row], FF.shift[row], FF.C10[row]};
          VDW(FFarg, rr_dot, scaling, result, FF.Use1264);
          if(result[0] > FF.OverlapCriteria){ flag = true; }
          if(rr_dot < 0.01) { flag = true; } //DistanceCheck//
          Evdw += result[0];
        }
        if (!FF.noCharges && rr_dot < FF.CutOffCoul)
        {
          const double r = sqrt(rr_dot);
          const double scalingCoul = scalingCoulombA * 1.0;
          double resultCoul[2] = {0.0, 0.0};
          CoulombReal(chargeA, P.q[s], r, scalingCoul, resultCoul, Box.Prefactor, Box.Alpha);
          Ereal += resultCoul[0];
        }
      }
    }
  }
  const double3 anchor = sp[0]; //read before the reductions touch shared memory//
  sdata[threadIdx.x]                  = Evdw;
  sdata[threadIdx.x + blockDim.x]     = Ereal;
  sdata[threadIdx.x + 2 * blockDim.x] = flag ? 1.0 : 0.0;
  __syncthreads();
  int i_red = blockDim.x / 2;
  while(i_red != 0)
  {
    if(threadIdx.x < i_red)
    {
      sdata[threadIdx.x]                  += sdata[threadIdx.x + i_red];
      sdata[threadIdx.x + blockDim.x]     += sdata[threadIdx.x + i_red + blockDim.x];
      sdata[threadIdx.x + 2 * blockDim.x] += sdata[threadIdx.x + i_red + 2 * blockDim.x];
    }
    __syncthreads();
    i_red /= 2;
  }
  if(threadIdx.x == 0)
  {
    outVDW[blockIdx.x]    = sdata[0];
    outReal[blockIdx.x]   = sdata[blockDim.x];
    outFlag[blockIdx.x]   = (sdata[2 * blockDim.x] > 0.0) ? 1 : 0;
    outAnchor[blockIdx.x] = anchor;
  }
}

//Kernel B (B2): Fourier for surviving trials. cross = 2 sum_k temp Re[S_frame conj(ck_cross)] over sites  //
//[crossFirstSite, Nsites); self = sum_k temp |ck_all|^2 built from ALL guest sites INCLUDING the anchor. //
//Same k packing / gating / prefactors as Fourier_Ewald_Diff, whose insertion result this reproduces      //
//(same-type term with an empty adsorbate Eik = temp*|ck_new|^2; cross term = 2 * temp * (F . ck_new)).   //
__global__ void WidomScan_TrialFourier(Boxsize Box, const Complex* FrameworkEik, WidomScanParams P,
                                       const size_t* trialIds, size_t nTrials, size_t kpoints, double* outCross, double* outSelf)
{
  //Dynamic shared layout: [0, 2*blockDim) reduction slots cross/self, then WIDOMSCAN_MAXSITES double3 sites.//
  extern __shared__ double sdata[];
  double3* sp = (double3*)(sdata + 2 * blockDim.x);
  if(blockIdx.x >= nTrials) return;
  const size_t g = trialIds[blockIdx.x];
  const size_t voxel = g / P.X; const size_t sample = g % P.X;
  if(threadIdx.x == 0) WidomScan_TrialSites(P, Box.Cell, voxel, sample, sp);
  __syncthreads();
  const double alpha = Box.Alpha; const double alpha_squared = alpha * alpha;
  const double prefactor = Box.Prefactor * (2.0 * M_PI / Box.Volume);
  const size_t ky_max = Box.kmax.y;
  const size_t kz_max = Box.kmax.z;
  const double3 ax = {Box.InverseCell[0], Box.InverseCell[3], Box.InverseCell[6]};
  const double3 ay = {Box.InverseCell[1], Box.InverseCell[4], Box.InverseCell[7]};
  const double3 az = {Box.InverseCell[2], Box.InverseCell[5], Box.InverseCell[8]};
  double Ecross = 0.0, Eself = 0.0;
  for(size_t kxyz = threadIdx.x; kxyz < kpoints; kxyz += blockDim.x)
  {
    int kz = kxyz%(2 * kz_max + 1) - kz_max;
    int kxy= kxyz/(2 * kz_max + 1);
    int kx = kxy /(2 * ky_max + 1);
    int ky = kxy %(2 * ky_max + 1) - ky_max;
    double ksqr = static_cast<double>(kx * kx + ky * ky + kz * kz);
    double3 kvec_x = ax * 2.0 * M_PI * (double) kx;
    double3 kvec_y = ay * 2.0 * M_PI * (double) ky;
    double3 kvec_z = az * 2.0 * M_PI * (double) kz;
    const double factor = (kx == 0) ? (1.0 * prefactor) : (2.0 * prefactor);
    double3 tempkvec = kvec_x + kvec_y + kvec_z;
    const double rksq = dot(tempkvec, tempkvec);
    if(Box.UseLAMMPSEwald) //Overwrite ksqr if we use the LAMMPS Setup for Ewald//
    {
      const double lx = Box.Cell[0]; const double ly = Box.Cell[4]; const double lz = Box.Cell[8];
      const double xy = Box.Cell[3]; const double xz = Box.Cell[6]; const double yz = Box.Cell[7];
      const double ux = 2*M_PI/lx;
      const double uy = 2*M_PI*(-xy)/lx/ly;
      const double uz = 2*M_PI*(xy*yz - ly*xz)/lx/ly/lz;
      const double vy = 2*M_PI/ly;
      const double vz = 2*M_PI*(-yz)/ly/lz;
      const double wz = 2*M_PI/lz;
      const double kvecx = kx*ux;
      const double kvecy = kx*uy + ky*vy;
      const double kvecz = kx*uz + ky*vz + kz*wz;
      ksqr  = kvecx*kvecx + kvecy*kvecy + kvecz*kvecz;
    }
    if((ksqr > 1e-10) && (ksqr < Box.ReciprocalCutOff))
    {
      const double temp = factor * std::exp((-0.25 / alpha_squared) * rksq) / rksq;
      double allr = 0.0, alli = 0.0, crr = 0.0, cri = 0.0;
      for(size_t s = 0; s < P.Nsites; s++)
      {
        const double phase = dot(tempkvec, sp[s]);
        const double ckr = P.q[s] * std::cos(phase);
        const double cki = P.q[s] * std::sin(phase);
        allr += ckr; alli += cki;
        if(s >= P.crossFirstSite) { crr += ckr; cri += cki; }
      }
      Ecross += temp * 2.0 * (FrameworkEik[kxyz].real * crr + FrameworkEik[kxyz].imag * cri);
      Eself  += temp * (allr * allr + alli * alli);
    }
  }
  sdata[threadIdx.x]              = Ecross;
  sdata[threadIdx.x + blockDim.x] = Eself;
  __syncthreads();
  int i_red = blockDim.x / 2;
  while(i_red != 0)
  {
    if(threadIdx.x < i_red)
    {
      sdata[threadIdx.x]              += sdata[threadIdx.x + i_red];
      sdata[threadIdx.x + blockDim.x] += sdata[threadIdx.x + i_red + blockDim.x];
    }
    __syncthreads();
    i_red /= 2;
  }
  if(threadIdx.x == 0) { outCross[blockIdx.x] = sdata[0]; outSelf[blockIdx.x] = sdata[blockDim.x]; }
}

//Host helper: chunked point passes (VDW/real/minR/flag for one probe type+charge, and optionally the//
//reciprocal cross term) over a host list of points.                                                  //
static void WidomScan_RunPointPass(Simulations& Sims, ForceField& FF, int3 NComps, size_t probeType, double probeCharge, bool DoFourier, size_t kpoints,
                                   const std::vector<double3>& pts, std::vector<double>& Evdw, std::vector<double>& Ereal, std::vector<double>& MinR, std::vector<int>& Flag, std::vector<double>& Erecip)
{
  const size_t Npts = pts.size();
  const size_t Nthread = 128;
  const size_t MaxBatch = (size_t)1 << 20;
  const size_t Batch = std::min(MaxBatch, Npts);
  Evdw.assign(Npts, 0.0); Ereal.assign(Npts, 0.0); MinR.assign(Npts, 1.0e30); Flag.assign(Npts, 0); Erecip.assign(Npts, 0.0);
  if(Npts == 0) return;
  double3* d_pts; cudaMalloc(&d_pts, Batch * sizeof(double3));
  double* d_vdw; cudaMalloc(&d_vdw, Batch * sizeof(double));
  double* d_real; cudaMalloc(&d_real, Batch * sizeof(double));
  double* d_minr; cudaMalloc(&d_minr, Batch * sizeof(double));
  int*    d_flag; cudaMalloc(&d_flag, Batch * sizeof(int));
  double* d_four = nullptr; if(DoFourier) cudaMalloc(&d_four, Batch * sizeof(double));
  for(size_t offset = 0; offset < Npts; offset += Batch)
  {
    const size_t n = std::min(Batch, Npts - offset);
    cudaMemcpy(d_pts, pts.data() + offset, n * sizeof(double3), cudaMemcpyHostToDevice);
    WidomScan_PointPass<<<n, Nthread, 4 * Nthread * sizeof(double)>>>(Sims.Box, Sims.d_a, FF, NComps, probeType, probeCharge, d_pts, n, d_vdw, d_real, d_minr, d_flag);
    checkCUDAErrorVDW("error in WidomScan_PointPass kernel"); cudaDeviceSynchronize(); checkCUDAErrorVDW("error in WidomScan_PointPass kernel (after sync)");
    cudaMemcpy(Evdw.data() + offset, d_vdw, n * sizeof(double), cudaMemcpyDeviceToHost);
    cudaMemcpy(Ereal.data() + offset, d_real, n * sizeof(double), cudaMemcpyDeviceToHost);
    cudaMemcpy(MinR.data() + offset, d_minr, n * sizeof(double), cudaMemcpyDeviceToHost);
    cudaMemcpy(Flag.data() + offset, d_flag, n * sizeof(int), cudaMemcpyDeviceToHost);
    if(DoFourier)
    {
      WidomScan_PointFourier<<<n, Nthread, Nthread * sizeof(double)>>>(Sims.Box, Sims.Box.FrameworkEik, d_pts, n, kpoints, probeCharge, d_four);
      checkCUDAErrorVDW("error in WidomScan_PointFourier kernel"); cudaDeviceSynchronize(); checkCUDAErrorVDW("error in WidomScan_PointFourier kernel (after sync)");
      cudaMemcpy(Erecip.data() + offset, d_four, n * sizeof(double), cudaMemcpyDeviceToHost);
    }
  }
  cudaFree(d_pts); cudaFree(d_vdw); cudaFree(d_real); cudaFree(d_minr); cudaFree(d_flag); if(DoFourier) cudaFree(d_four);
}

//Write one .cube in the exact layout WriteWidomEnergyGrid uses (triclinic-correct voxel vectors, Bohr).//
static void WidomScan_WriteCube(const std::string& filename, const std::string& title, const std::string& subtitle, const double* C, int nx, int ny, int nz, const std::vector<double>& vals)
{
  const double ANG_TO_BOHR = 1.8897259885789;
  std::ofstream f(filename, std::ios::out);
  f << title << "\n" << subtitle << "\n";
  f << std::fixed << std::setprecision(6);
  f << "    1    0.000000    0.000000    0.000000\n";
  f << std::scientific << std::setprecision(6);
  f << nx << " " << (C[0]/nx)*ANG_TO_BOHR << " " << (C[1]/nx)*ANG_TO_BOHR << " " << (C[2]/nx)*ANG_TO_BOHR << "\n";
  f << ny << " " << (C[3]/ny)*ANG_TO_BOHR << " " << (C[4]/ny)*ANG_TO_BOHR << " " << (C[5]/ny)*ANG_TO_BOHR << "\n";
  f << nz << " " << (C[6]/nz)*ANG_TO_BOHR << " " << (C[7]/nz)*ANG_TO_BOHR << " " << (C[8]/nz)*ANG_TO_BOHR << "\n";
  f << "    1    1.000000    0.000000    0.000000    0.000000\n";
  for(int ix = 0; ix < nx; ix++)
    for(int iy = 0; iy < ny; iy++)
    {
      int col = 0;
      for(int iz = 0; iz < nz; iz++)
      {
        const size_t v = (size_t)ix*(size_t)ny*(size_t)nz + (size_t)iy*(size_t)nz + (size_t)iz;
        f << " " << std::setw(13) << vals[v];
        if(++col % 6 == 0) { f << "\n"; }
      }
      if(col % 6 != 0) f << "\n";
    }
  f.close();
}

//================================================================================================//
//  Driver. One-shot, non-MC. Called from main.cpp right after Compute_EnergyGrid's hook, only when   //
//  ComputeWidomEnergyGrid is on AND WidomEnergyGridMethod is scan|stratified.                        //
//================================================================================================//
void Compute_WidomScanGrid(Variables& Vars, size_t systemId)
{
  Components&  SystemComponents = Vars.SystemComponents[systemId];
  Simulations& Sims             = Vars.Sims[systemId];
  ForceField&  FF               = Vars.device_FF; //device pointers; scalars identical to host copy//
  Boxsize&     HostBox          = Vars.Box[systemId];
  FILE*        OUT              = SystemComponents.OUTPUT;
  const double K                = Vars.Constants.energy_to_kelvin;
  if(!SystemComponents.ComputeWidomEnergyGrid) return;
  if(SystemComponents.WidomEnergyGridMethod == MC) return;
  const int  method   = SystemComponents.WidomEnergyGridMethod;
  const char* mname_method = (method == SCAN) ? "scan" : "stratified";
  const double tstart_all = omp_get_wtime();

  fprintf(OUT, "\n================= WIDOM ENERGY GRID: ONE-SHOT %s GENERATOR (NOT MC-SAMPLED) =================\n", (method == SCAN) ? "SCAN (METHOD 1)" : "STRATIFIED (METHOD 2)");

  //--- Seed: user-set, else derived from RandomSeed via a splitmix64 mix (read_movies_stats_print cannot see Vars.Random) ---//
  if(!SystemComponents.WidomEnergyGridSeedSet)
  {
    SystemComponents.WidomEnergyGridSeed = WidomScan_splitmix64((unsigned long long)(long long)Vars.Random.RANDOMSEED);
    fprintf(OUT, "WidomScanGrid: seed derived from RandomSeed %d via splitmix64 -> %llu\n", Vars.Random.RANDOMSEED, SystemComponents.WidomEnergyGridSeed);
  }
  else fprintf(OUT, "WidomScanGrid: user-set seed %llu\n", SystemComponents.WidomEnergyGridSeed);
  const unsigned long long seed = SystemComponents.WidomEnergyGridSeed;

  //--- Cell (fresh host copy of the device box, like the MC phase-end write) and lattice ---//
  cudaMemcpy(HostBox.Cell,        Sims.Box.Cell,        9 * sizeof(double), cudaMemcpyDeviceToHost);
  cudaMemcpy(HostBox.InverseCell, Sims.Box.InverseCell, 9 * sizeof(double), cudaMemcpyDeviceToHost);
  HostBox.Volume = Sims.Box.Volume;
  const double* C = HostBox.Cell;
  const int nx = SystemComponents.WidomEnergyGridPoints.x;
  const int ny = SystemComponents.WidomEnergyGridPoints.y;
  const int nz = SystemComponents.WidomEnergyGridPoints.z;
  const size_t Nvox = (size_t)nx * (size_t)ny * (size_t)nz;
  const int3 NComps = SystemComponents.NComponents;
  const size_t kpoints = ((size_t)Sims.Box.kmax.x + 1) * (2 * (size_t)Sims.Box.kmax.y + 1) * (2 * (size_t)Sims.Box.kmax.z + 1);
  const bool HaveEik = (Sims.Box.FrameworkEik != nullptr) && (SystemComponents.FrameworkEik.size() > 0);
  const double theta   = SystemComponents.WidomEnergyGridThreshold;   //internal units//
  const bool   thetaOn = theta < 1.0e29;
  const double Beta = SystemComponents.Beta;

  Allocate_WidomGridArrays(SystemComponents); //the SAME accumulators the MC path fills//

  //Voxel centers via the writer's exact expression (rows coincide 1:1 with MC-mode .grid rows)//
  std::vector<double3> Centers(Nvox);
  for(int ix = 0; ix < nx; ix++)
    for(int iy = 0; iy < ny; iy++)
      for(int iz = 0; iz < nz; iz++)
        Centers[(size_t)ix*(size_t)ny*(size_t)nz + (size_t)iy*(size_t)nz + (size_t)iz] = WidomGrid_VoxelCenter(C, nx, ny, nz, ix, iy, iz);

  std::string dirname = "WidomEnergyGrid/System_" + std::to_string(systemId) + "/";
  std::filesystem::path cwd = std::filesystem::current_path();
  std::filesystem::create_directories(cwd / dirname);

  for(int comp = NComps.y; comp < NComps.x; comp++)
  {
    const double tstart = omp_get_wtime();
    const size_t M = SystemComponents.Moleculesize[comp];
    std::string mname = (comp < (int)SystemComponents.MoleculeName.size()) ? SystemComponents.MoleculeName[comp] : ("Component_" + std::to_string(comp));
    if(M > WIDOMSCAN_MAXSITES || M == 0)
    {
      fprintf(OUT, "WARNING: WidomScanGrid: component %d (%s) has %zu sites (> %d supported), SKIPPING this component (no grid written for it)\n", comp, mname.c_str(), M, WIDOMSCAN_MAXSITES);
      continue;
    }
    if(SystemComponents.WidomGridSumW[comp].size() != Nvox) continue;

    //--- Rigid template from the .def: HostSystem[comp].pos/charge/Type[0..M) (MoleculeDefinitionParser) ---//
    const Atoms& Tmpl = SystemComponents.HostSystem[comp];
    std::vector<double3> sitevec(M); std::vector<double> q(M), proj(M, 0.0); std::vector<size_t> type(M);
    for(size_t a = 0; a < M; a++) { sitevec[a] = Tmpl.pos[a] - Tmpl.pos[0]; q[a] = Tmpl.charge[a]; type[a] = Tmpl.Type[a]; }
    //linear molecule? (fibonacci path needs it: one direction defines the orientation)//
    bool linear = (M <= 2);
    double3 u = {0.0, 0.0, 1.0};
    if(M >= 2)
    {
      const double L = std::sqrt(dot(sitevec[1], sitevec[1]));
      if(L > 1e-12) u = sitevec[1] * (1.0 / L);
      linear = (L > 1e-12);
      for(size_t a = 1; a < M && linear; a++)
      {
        proj[a] = dot(sitevec[a], u);
        const double3 perp = sitevec[a] - u * proj[a];
        if(std::sqrt(dot(perp, perp)) > 1e-6) linear = false;
      }
    }
    size_t X = SystemComponents.WidomEnergyGridTrials;
    if(method == SCAN && M == 1) X = 1; //monatomic: orientation-free, exactly one evaluation per center//
    int scheme = SystemComponents.WidomEnergyGridOrientationScheme;
    if(method == STRATIFIED) scheme = RANDOM_ORIENTATION;
    if(method == SCAN && scheme == FIBONACCI && M > 1 && !linear)
    {
      fprintf(OUT, "WARNING: WidomScanGrid: component %d (%s) is not linear; the fibonacci scheme is defined for linear molecules only, forcing random orientations\n", comp, mname.c_str());
      scheme = RANDOM_ORIENTATION;
    }
    //record the scheme actually used for THIS component only (the .grid header reads it); the global field is never mutated//
    if((size_t)comp < SystemComponents.WidomGridSchemeUsed.size()) SystemComponents.WidomGridSchemeUsed[comp] = scheme;
    const bool DoEwaldComp = !FF.noCharges && SystemComponents.hasPartialCharge[comp];
    if(DoEwaldComp && !HaveEik)
    {
      //Without the structure factors the reciprocal cross AND the |dck|^2 self term are missing while the exclusion constant//
      //(~ -self) would still be subtracted: every E_t would be biased by about -Excl. Not a usable grid: skip the component.//
      fprintf(OUT, "WARNING: WidomScanGrid: component %d (%s) carries charges but the framework structure factors are unavailable; an Ewald-incomplete grid would be biased by about -(ExclusionIntra+ExclusionAtom), SKIPPING this component (no grid written for it)\n", comp, mname.c_str());
      continue;
    }
    const bool DoFourier = DoEwaldComp && HaveEik;
    double ExclConst = 0.0;
    if(DoEwaldComp && SystemComponents.ExclusionIntra.size() > (size_t)comp && SystemComponents.ExclusionAtom.size() > (size_t)comp)
      ExclConst = SystemComponents.ExclusionIntra[comp] + SystemComponents.ExclusionAtom[comp];
    const double TailConst = TailCorrectionDifference(SystemComponents, comp, FF.size, Sims.Box.Volume, INSERTION);

    fprintf(OUT, "WidomScanGrid: component %d (%s): %zu sites, anchor = site 0 (%s), %s, method %s, X = %zu trials/voxel, scheme %s, %d x %d x %d voxels (%zu), %zu k-vectors, Ewald %s\n",
            comp, mname.c_str(), M, (type[0] < SystemComponents.PseudoAtoms.Name.size()) ? SystemComponents.PseudoAtoms.Name[type[0]].c_str() : "?",
            linear ? "linear" : "non-linear", mname_method, X, (scheme == FIBONACCI) ? "fibonacci" : "random", nx, ny, nz, Nvox, kpoints, DoFourier ? "on" : "off");
    fprintf(OUT, "WidomScanGrid: constants (internal units): ExclusionIntra+ExclusionAtom = %.10g, Tail = %.10g; threshold %s; beta = %.10g\n",
            ExclConst, TailConst, thetaOn ? "on" : "off", Beta);

    //--- Device copies of the template + Fibonacci table ---//
    WidomScanParams P;
    P.method = method; P.scheme = scheme; P.seed = seed; P.X = X; P.nx = nx; P.ny = ny; P.nz = nz; P.Nsites = M;
    P.firstSite = (method == SCAN) ? 1 : 0; P.crossFirstSite = (method == SCAN) ? 1 : 0;
    cudaMalloc(&P.sitevec, M * sizeof(double3)); cudaMemcpy(P.sitevec, sitevec.data(), M * sizeof(double3), cudaMemcpyHostToDevice);
    cudaMalloc(&P.proj,    M * sizeof(double));  cudaMemcpy(P.proj,    proj.data(),    M * sizeof(double),  cudaMemcpyHostToDevice);
    cudaMalloc(&P.q,       M * sizeof(double));  cudaMemcpy(P.q,       q.data(),       M * sizeof(double),  cudaMemcpyHostToDevice);
    cudaMalloc(&P.type,    M * sizeof(size_t));  cudaMemcpy(P.type,    type.data(),    M * sizeof(size_t),  cudaMemcpyHostToDevice);
    std::vector<double3> fib(X);
    {
      //spherical Fibonacci points on S^2 (Gonzalez 2010): z uniform in (-1,1), azimuth stepping by the golden angle//
      const double golden = (1.0 + std::sqrt(5.0)) / 2.0;
      for(size_t t = 0; t < X; t++)
      {
        const double z = 1.0 - 2.0 * ((double)t + 0.5) / (double)X;
        const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        const double phi = 2.0 * M_PI * (double)t / golden;
        fib[t] = {r * std::cos(phi), r * std::sin(phi), z};
      }
    }
    cudaMalloc(&P.fib, X * sizeof(double3)); cudaMemcpy(P.fib, fib.data(), X * sizeof(double3), cudaMemcpyHostToDevice);

    //--- Stage A: anchor (site 0, charge q_0) at every voxel center: VDW, real, recip-cross, minR, overlap flag ---//
    //(SCAN reuses these for all X orientations; STRATIFIED uses them only for the reference-configuration search)//
    std::vector<double> A_vdw, A_real, A_minR, A_recip; std::vector<int> A_flag;
    const double tA = omp_get_wtime();
    WidomScan_RunPointPass(Sims, FF, NComps, type[0], q[0], DoFourier && (method == SCAN), kpoints, Centers, A_vdw, A_real, A_minR, A_flag, A_recip);
    fprintf(OUT, "WidomScanGrid: Stage A anchor pass over %zu voxel centers took %.5f secs\n", Nvox, omp_get_wtime() - tA);
    {
      size_t nflag = 0; double vmin = 1e300, vmax = -1e300, rmin = 1e300, rmax = -1e300;
      for(size_t v = 0; v < Nvox; v++)
      {
        if(A_flag[v]) nflag++;
        else { vmin = std::min(vmin, A_vdw[v]); vmax = std::max(vmax, A_vdw[v]); }
        rmin = std::min(rmin, A_minR[v]); rmax = std::max(rmax, A_minR[v]);
      }
      fprintf(OUT, "WidomScanGrid: Stage A diagnostics: %zu of %zu centers overlap for the anchor type; anchor VDW over clean centers in [%.3f, %.3f] K; minR over all centers in [%.4f, %.4f] A\n",
              nflag, Nvox, (nflag < Nvox) ? vmin * K : 0.0, (nflag < Nvox) ? vmax * K : 0.0, rmin, rmax);
    }

    //--- Device buffers for the trial passes ---//
    const size_t Nthread = 128;
    size_t Chunk = ((size_t)1 << 20) / X * X; if(Chunk < X) Chunk = X; //whole voxels per chunk (a voxel never straddles a chunk)//
    const size_t NT = Nvox * X;
    const size_t Buf = std::min(Chunk, NT);
    size_t* d_ids;   cudaMalloc(&d_ids,   Buf * sizeof(size_t));
    size_t* d_sids;  cudaMalloc(&d_sids,  Buf * sizeof(size_t));
    double* d_vdw;   cudaMalloc(&d_vdw,   Buf * sizeof(double));
    double* d_real;  cudaMalloc(&d_real,  Buf * sizeof(double));
    int*    d_flag;  cudaMalloc(&d_flag,  Buf * sizeof(int));
    double3* d_anc;  cudaMalloc(&d_anc,   Buf * sizeof(double3));
    double* d_cross; cudaMalloc(&d_cross, Buf * sizeof(double));
    double* d_self;  cudaMalloc(&d_self,  Buf * sizeof(double));

    //--- Mandatory self-calibration: ONE reference configuration through the production MC path vs the kernels ---//
    double CalibResidual = 0.0; bool CalibDone = false; size_t refVoxel = 0;
    {
      //candidate anchors: the 32 clean centers with the lowest anchor energy; take the first whose trial 0 is NOT a wall//
      //(a W > 0 reference exercises the full composition), else fall back to the lowest-energy candidate.            //
      std::vector<std::pair<double, size_t>> cand;
      for(size_t v = 0; v < Nvox; v++) if(!A_flag[v]) cand.push_back({A_vdw[v] + A_real[v] + A_recip[v], v});
      std::sort(cand.begin(), cand.end());
      if(cand.size() > 32) cand.resize(32);
      const bool found = !cand.empty();
      WidomScanParams Pcal = P; Pcal.firstSite = 0; Pcal.crossFirstSite = 0; //(i) kernel composition, all sites//
      double k_vdw = 0.0, k_real = 0.0, k_cross = 0.0, k_self = 0.0; int k_flag = 1;
      if(!found) fprintf(OUT, "WARNING: WidomScanGrid: every voxel center overlaps the framework for the anchor type; self-calibration skipped\n");
      else
      {
        for(size_t c = 0; c < cand.size(); c++)
        {
          refVoxel = cand[c].second;
          const size_t gref = refVoxel * X;
          cudaMemcpy(d_ids, &gref, sizeof(size_t), cudaMemcpyHostToDevice);
          WidomScan_TrialVDWReal<<<1, Nthread, 3 * Nthread * sizeof(double) + WIDOMSCAN_MAXSITES * sizeof(double3)>>>(Sims.Box, Sims.d_a, FF, NComps, Pcal, d_ids, 1, d_vdw, d_real, d_flag, d_anc);
          checkCUDAErrorVDW("error in WidomScan_TrialVDWReal (calibration)"); cudaDeviceSynchronize(); checkCUDAErrorVDW("error in WidomScan_TrialVDWReal (calibration) (after sync)");
          cudaMemcpy(&k_vdw, d_vdw, sizeof(double), cudaMemcpyDeviceToHost);
          cudaMemcpy(&k_real, d_real, sizeof(double), cudaMemcpyDeviceToHost);
          cudaMemcpy(&k_flag, d_flag, sizeof(int), cudaMemcpyDeviceToHost);
          if(k_flag == 0) break;
        }
        if(k_flag != 0)
        {
          refVoxel = cand[0].second; //fallback: lowest-energy candidate (its trial 0 is a wall; composition is still checked)//
          const size_t gref = refVoxel * X;
          cudaMemcpy(d_ids, &gref, sizeof(size_t), cudaMemcpyHostToDevice);
          WidomScan_TrialVDWReal<<<1, Nthread, 3 * Nthread * sizeof(double) + WIDOMSCAN_MAXSITES * sizeof(double3)>>>(Sims.Box, Sims.d_a, FF, NComps, Pcal, d_ids, 1, d_vdw, d_real, d_flag, d_anc);
          checkCUDAErrorVDW("error in WidomScan_TrialVDWReal (calibration)"); cudaDeviceSynchronize(); checkCUDAErrorVDW("error in WidomScan_TrialVDWReal (calibration) (after sync)");
          cudaMemcpy(&k_vdw, d_vdw, sizeof(double), cudaMemcpyDeviceToHost);
          cudaMemcpy(&k_real, d_real, sizeof(double), cudaMemcpyDeviceToHost);
          cudaMemcpy(&k_flag, d_flag, sizeof(int), cudaMemcpyDeviceToHost);
        }
        const size_t gref = refVoxel * X;
        cudaMemcpy(d_ids, &gref, sizeof(size_t), cudaMemcpyHostToDevice);
        if(DoFourier)
        {
          WidomScan_TrialFourier<<<1, Nthread, 2 * Nthread * sizeof(double) + WIDOMSCAN_MAXSITES * sizeof(double3)>>>(Sims.Box, Sims.Box.FrameworkEik, Pcal, d_ids, 1, kpoints, d_cross, d_self);
          checkCUDAErrorVDW("error in WidomScan_TrialFourier (calibration)"); cudaDeviceSynchronize(); checkCUDAErrorVDW("error in WidomScan_TrialFourier (calibration) (after sync)");
          cudaMemcpy(&k_cross, d_cross, sizeof(double), cudaMemcpyDeviceToHost);
          cudaMemcpy(&k_self,  d_self,  sizeof(double), cudaMemcpyDeviceToHost);
        }
        const double E_kernel = k_vdw + k_real + k_cross + k_self - ExclConst + TailConst;
        //(ii) production path: the SAME sites staged into Sims.New/Old, Calculate_Multiple_Trial_Energy_VDWReal (1 trial, chain = whole molecule), GPU_EwaldDifference_General(INSERTION), tail//
        std::vector<double3> sp(M);
        double3* d_sp; cudaMalloc(&d_sp, M * sizeof(double3));
        WidomScan_EmitSites<<<1, 1>>>(P, Sims.Box, refVoxel, 0, d_sp);
        checkCUDAErrorVDW("error in WidomScan_EmitSites"); cudaDeviceSynchronize(); checkCUDAErrorVDW("error in WidomScan_EmitSites (after sync)");
        cudaMemcpy(sp.data(), d_sp, M * sizeof(double3), cudaMemcpyDeviceToHost);
        cudaFree(d_sp);
        std::vector<double> one(M, 1.0); std::vector<size_t> molid(M, 0);
        cudaMemcpy(Sims.New.pos,       sp.data(),   M * sizeof(double3), cudaMemcpyHostToDevice);
        cudaMemcpy(Sims.New.scale,     one.data(),  M * sizeof(double),  cudaMemcpyHostToDevice);
        cudaMemcpy(Sims.New.charge,    q.data(),    M * sizeof(double),  cudaMemcpyHostToDevice);
        cudaMemcpy(Sims.New.scaleCoul, one.data(),  M * sizeof(double),  cudaMemcpyHostToDevice);
        cudaMemcpy(Sims.New.Type,      type.data(), M * sizeof(size_t),  cudaMemcpyHostToDevice);
        cudaMemcpy(Sims.New.MolID,     molid.data(),M * sizeof(size_t),  cudaMemcpyHostToDevice);
        size_t NHostAtom = 0; size_t NGuestAtom = 0;
        for(size_t i = 0; i < (size_t)NComps.y; i++)      NHostAtom  += SystemComponents.Moleculesize[i] * SystemComponents.NumberOfMolecule_for_Component[i];
        for(size_t i = NComps.y; i < (size_t)NComps.x; i++) NGuestAtom += SystemComponents.Moleculesize[i] * SystemComponents.NumberOfMolecule_for_Component[i];
        const size_t Atomsize = NHostAtom + NGuestAtom;
        const size_t chainsize = M; const size_t NTrials = 1;
        size_t HG_Nthread=0; size_t HG_Nblock=0; Setup_threadblock(NHostAtom  * chainsize, HG_Nblock, HG_Nthread);
        size_t GG_Nthread=0; size_t GG_Nblock=0; Setup_threadblock(NGuestAtom * chainsize, GG_Nblock, GG_Nthread);
        const size_t HGGG_Nthread = std::max(HG_Nthread, GG_Nthread);
        const size_t HGGG_Nblock  = HG_Nblock + GG_Nblock;
        double p_vdw = 0.0, p_real = 0.0; bool p_flag = false;
        if(Atomsize != 0 && HGGG_Nblock > 0)
        {
          Sims.device_flag[0] = false;
          Calculate_Multiple_Trial_Energy_VDWReal<<<HGGG_Nblock * NTrials, HGGG_Nthread, 2 * HGGG_Nthread * sizeof(double)>>>(Sims.Box, Sims.d_a, Sims.New, FF, Sims.Blocksum, comp, Atomsize, Sims.device_flag, Atomsize * NTrials * chainsize, chainsize, HGGG_Nblock, HG_Nblock, NComps, Sims.ExcludeList);
          checkCUDAErrorVDW("error in Calculate_Multiple_Trial_Energy_VDWReal (WidomScanGrid calibration)"); cudaDeviceSynchronize(); checkCUDAErrorVDW("error in Calculate_Multiple_Trial_Energy_VDWReal (WidomScanGrid calibration) (after sync)");
          cudaDeviceSynchronize();
          for(size_t ijk = 0; ijk < HGGG_Nblock; ijk++)               p_vdw  += Sims.Blocksum[ijk];
          for(size_t ijk = HGGG_Nblock; ijk < 2 * HGGG_Nblock; ijk++) p_real += Sims.Blocksum[ijk];
          p_flag = Sims.device_flag[0];
          Sims.device_flag[0] = false;
        }
        double p_gg = 0.0, p_hg = 0.0;
        if(DoEwaldComp)
        {
          //stage exactly what Initialize_WaveVector_General(INSERTION, Location 0) reads: Old[0] = first bead, New[0..M-2] = the rest//
          cudaMemcpy(Sims.Old.pos,       &sp[0],  sizeof(double3), cudaMemcpyHostToDevice);
          cudaMemcpy(Sims.Old.scale,     &one[0], sizeof(double),  cudaMemcpyHostToDevice);
          cudaMemcpy(Sims.Old.charge,    &q[0],   sizeof(double),  cudaMemcpyHostToDevice);
          cudaMemcpy(Sims.Old.scaleCoul, &one[0], sizeof(double),  cudaMemcpyHostToDevice);
          if(M > 1)
          {
            cudaMemcpy(Sims.New.pos,       &sp[1],  (M - 1) * sizeof(double3), cudaMemcpyHostToDevice);
            cudaMemcpy(Sims.New.scale,     &one[1], (M - 1) * sizeof(double),  cudaMemcpyHostToDevice);
            cudaMemcpy(Sims.New.charge,    &q[1],   (M - 1) * sizeof(double),  cudaMemcpyHostToDevice);
            cudaMemcpy(Sims.New.scaleCoul, &one[1], (M - 1) * sizeof(double),  cudaMemcpyHostToDevice);
          }
          const double2 Scale = {1.0, 1.0};
          const double2 EwaldE = GPU_EwaldDifference_General(Sims, FF, SystemComponents, comp, INSERTION, 0, Scale);
          p_gg = EwaldE.x; p_hg = EwaldE.y;
          cudaDeviceSynchronize();
        }
        const double p_tail = TailCorrectionDifference(SystemComponents, comp, FF.size, Sims.Box.Volume, INSERTION);
        const double E_prod = p_vdw + p_real + p_gg + p_hg + p_tail;
        CalibResidual = E_kernel - E_prod; CalibDone = true;
        fprintf(OUT, "WidomScanGrid: SELF-CALIBRATION at voxel %zu, trial 0 (anchor %.5f %.5f %.5f): kernel  VDW %.6f real %.6f cross %.6f self-excl %.6f tail %.6f total %.6f [K]\n",
                refVoxel, sp[0].x, sp[0].y, sp[0].z, k_vdw * K, k_real * K, k_cross * K, (k_self - ExclConst) * K, TailConst * K, E_kernel * K);
        fprintf(OUT, "WidomScanGrid: SELF-CALIBRATION                                          : MC path VDW %.6f real %.6f HGEwald %.6f GGEwald %.6f tail %.6f total %.6f [K]; overlap flags kernel %d / MC %d\n",
                p_vdw * K, p_real * K, p_hg * K, p_gg * K, p_tail * K, E_prod * K, k_flag, (int)p_flag);
        fprintf(OUT, "WidomScanGrid: SELF-CALIBRATION residual (kernel - MC path) = %.6f K%s\n", CalibResidual * K,
                (std::fabs(CalibResidual * K) > 5.0) ? "   <<<<< HARD WARNING: |residual| > 5 K, the scan composition does NOT reproduce the production energy! >>>>>" : " (OK, <= 5 K)");
        if(k_flag != (int)p_flag) fprintf(OUT, "WidomScanGrid: HARD WARNING: overlap flag differs between the kernel and the MC path at the reference configuration!\n");
      }
    }

    //--- Fourier pre-filter margin (threshold on, Ewald on): RIGOROUS, no heuristic and no measured bound.                       ---//
    //--- For every trial  E_t = E_vdw + E_real + E_cross + E_self - Excl + Tail  with  E_self >= 0  and                            ---//
    //---   |E_cross(sites in the Fourier cross set)| <= (sum_s |q_s|) * PhiBound,  PhiBound = sum_k 2 temp_k |F_k|  (kernel above), ---//
    //--- so  E_t >= E_vdw + E_real [+ A_recip, SCAN: the anchor's cross term is exact from Stage A] - margin - Excl + Tail.        ---//
    //--- A trial whose bound is already >= theta is censored without its Fourier pass; a false censor is impossible. The plan's    ---//
    //--- voxel-level rule (b) with a measured M_O is superseded by this per-trial bound (B1 runs for all non-wall-voxel trials     ---//
    //--- anyway, so rule (b) could only ever save the Fourier pass, which this does soundly). Rule (a) stays a point-level skip.  ---//
    double PhiBound = 0.0, Qcross = 0.0, PrefilterMargin = 0.0;
    const bool prefilterOn = DoFourier && thetaOn;
    if(prefilterOn)
    {
      double* d_pb; cudaMalloc(&d_pb, sizeof(double));
      WidomScan_RecipBound<<<1, Nthread, Nthread * sizeof(double)>>>(Sims.Box, Sims.Box.FrameworkEik, kpoints, d_pb);
      checkCUDAErrorVDW("error in WidomScan_RecipBound kernel"); cudaDeviceSynchronize(); checkCUDAErrorVDW("error in WidomScan_RecipBound kernel (after sync)");
      cudaMemcpy(&PhiBound, d_pb, sizeof(double), cudaMemcpyDeviceToHost); cudaFree(d_pb);
      for(size_t s = P.crossFirstSite; s < M; s++) Qcross += std::fabs(q[s]);
      PrefilterMargin = Qcross * PhiBound * (1.0 + 1.0e-12) + 1.0 / K; //+1 K slack covers fp rounding of the bound itself//
      double Rmeas = 0.0; //for information only: the largest |unit reciprocal potential| actually seen at a clean voxel center//
      if(method == SCAN && std::fabs(q[0]) > 1e-12) for(size_t v = 0; v < Nvox; v++) if(!A_flag[v]) Rmeas = std::max(Rmeas, std::fabs(A_recip[v] / q[0]));
      fprintf(OUT, "WidomScanGrid: Fourier pre-filter (rigorous): PhiBound = sum_k 2 temp_k |F_k| = %.3f K/e (largest |unit reciprocal| seen at a clean center: %.3f K/e), sum|q| over the Fourier-cross sites = %.6g e, margin = %.3f K; a trial with E_vdw+E_real%s - Excl + Tail - margin >= theta is provably >= theta and skips the Fourier pass\n",
              PhiBound * K, Rmeas * K, Qcross, PrefilterMargin * K, (method == SCAN) ? " + anchor recip" : "");
    }

    //--- Per-voxel point-level classification (SCAN only): rule (a) ---//
    //wallVoxel: anchor overlaps (exact trial rule on the anchor site: identical in every orientation) or minR < 0.9 A (hard-core rule)//
    std::vector<unsigned char> wallVoxel(Nvox, 0);
    size_t nWallVox = 0, nHardCoreVox = 0;
    if(method == SCAN)
    {
      for(size_t v = 0; v < Nvox; v++)
        if(A_flag[v] || A_minR[v] < 0.9) { wallVoxel[v] = 1; nWallVox++; if(!A_flag[v]) nHardCoreVox++; }
      fprintf(OUT, "WidomScanGrid: Stage A classification: %zu wall voxels (%zu of them by the 0.9 A hard-core rule alone), %zu voxels enter Stage B\n",
              nWallVox, nHardCoreVox, Nvox - nWallVox);
    }

    //--- Optional raw per-trial dump in the existing WidomSamples_* format (positions = anchor) ---//
    FILE* raw = nullptr;
    if(SystemComponents.WidomEnergyGridRawDump)
    {
      std::string fname = dirname + "WidomSamples_" + std::to_string(comp) + "_" + mname + ".dat";
      raw = fopen((cwd / fname).c_str(), "w");
      if(raw != nullptr)
      {
        fprintf(raw, "# x[A] y[A] z[A] RosenbluthW E_total[K] E_vdw[K] E_real[K] E_ewald[K] E_tail[K] (first-bead position; energies incl. Ewald reciprocal)\n");
        fprintf(raw, "# generator=%s: one line per NON-WALL trial whose Fourier pass ran, in fixed (voxel, trial) order; every energy is complete; W is the unthresholded exp(-beta E_total); censored trials (E_total >= theta) are included; trials censored by the rigorous Fourier pre-filter (provably E_total >= theta, Fourier never run) are NOT written\n", mname_method);
        SystemComponents.WidomGridRawFiles[comp] = raw; //closed by WriteWidomEnergyGrid//
      }
      else fprintf(OUT, "WARNING: WidomEnergyGrid: could not open raw dump file %s, raw dump disabled for this component\n", fname.c_str());
    }

    //--- Stage B / main loop: fixed chunk traversal, ordered host accumulation ---//
    std::vector<size_t> ids; ids.reserve(Buf);
    std::vector<size_t> sids; sids.reserve(Buf);
    std::vector<size_t> sids2; sids2.reserve(Buf);
    std::vector<double> h_vdw(Buf), h_real(Buf), h_cross(Buf), h_self(Buf), h_cross2(Buf), h_self2(Buf);
    std::vector<int> h_flag(Buf);
    std::vector<double3> h_anc(Buf);
    std::vector<size_t> wallCount(Nvox, 0), censCount(Nvox, 0);
    std::vector<double> wbuf; wbuf.reserve(X);   //kept W's of the voxel being accumulated (error map second moment)//
    //per-trial scratch for one chunk, indexed by (g - g0)//
    std::vector<int>    t_state(Buf);            //0 = not evaluated (point-level skip), 1 = wall, 2 = evaluated//
    std::vector<size_t> t_slot(Buf), t_fslot(Buf);
    std::vector<unsigned char> t_pref(Buf);      //0 = Fourier in pass 1; 1 = pre-filtered, Fourier never run; 2 = pre-filtered, Fourier run in pass 2 (minE exactness)//
    std::vector<double> t_lb(Buf);               //pre-filtered trials: the rigorous lower bound on E_t//
    size_t nTrialsEvaluated = 0, nFourierEvaluated = 0, nPrefiltered = 0, nPass2 = 0;
    //E_t composition: ONE definition used by both passes and the accumulation, so a trial's energy is bitwise the same//
    //whichever pass evaluated it (this is what makes minE exactly theta-independent, not just up to rounding).        //
    auto composeEt = [&](size_t i, size_t v, double cross, double self, double& Evdw, double& Ereal, double& Eewald) -> double
    {
      Evdw = h_vdw[i]; Ereal = h_real[i];
      if(method == SCAN) { Evdw += A_vdw[v]; Ereal += A_real[v]; }
      double Ecross = 0.0;
      if(DoFourier && method == SCAN) Ecross += A_recip[v];
      Ecross += cross;
      Eewald = Ecross + self - ExclConst;
      return Evdw + Ereal + Eewald + TailConst;
    };
    const double tB = omp_get_wtime();
    for(size_t g0 = 0; g0 < NT; g0 += Chunk)
    {
      const size_t g1 = std::min(NT, g0 + Chunk);
      //trial ids to evaluate in this chunk (SCAN skips point-level wall voxels)//
      ids.clear();
      for(size_t g = g0; g < g1; g++)
      {
        const size_t v = g / X;
        t_state[g - g0] = 0;
        if(method == SCAN && wallVoxel[v]) continue;
        t_slot[g - g0] = ids.size();
        ids.push_back(g);
      }
      const size_t n = ids.size();
      if(n > 0)
      {
        cudaMemcpy(d_ids, ids.data(), n * sizeof(size_t), cudaMemcpyHostToDevice);
        WidomScan_TrialVDWReal<<<n, Nthread, 3 * Nthread * sizeof(double) + WIDOMSCAN_MAXSITES * sizeof(double3)>>>(Sims.Box, Sims.d_a, FF, NComps, P, d_ids, n, d_vdw, d_real, d_flag, d_anc);
        checkCUDAErrorVDW("error in WidomScan_TrialVDWReal kernel"); cudaDeviceSynchronize(); checkCUDAErrorVDW("error in WidomScan_TrialVDWReal kernel (after sync)");
        cudaMemcpy(h_vdw.data(),  d_vdw,  n * sizeof(double),  cudaMemcpyDeviceToHost);
        cudaMemcpy(h_real.data(), d_real, n * sizeof(double),  cudaMemcpyDeviceToHost);
        cudaMemcpy(h_flag.data(), d_flag, n * sizeof(int),     cudaMemcpyDeviceToHost);
        cudaMemcpy(h_anc.data(),  d_anc,  n * sizeof(double3), cudaMemcpyDeviceToHost);
        nTrialsEvaluated += n;
      }
      //pass-1 survivor compaction: non-wall trials minus the rigorous Fourier pre-filter//
      sids.clear();
      for(size_t i = 0; i < n; i++)
      {
        const size_t g = ids[i]; const size_t v = g / X; const size_t li = g - g0;
        if(h_flag[i]) { t_state[li] = 1; continue; }
        t_state[li] = 2; t_pref[li] = 0;
        if(!DoFourier) continue;
        if(prefilterOn)
        {
          double lb = h_vdw[i] + h_real[i];
          if(method == SCAN) lb += A_vdw[v] + A_real[v] + A_recip[v];
          lb = lb - PrefilterMargin - ExclConst + TailConst;
          if(lb >= theta) { t_pref[li] = 1; t_lb[li] = lb; nPrefiltered++; continue; } //provably E_t >= lb >= theta//
        }
        t_fslot[li] = sids.size();
        sids.push_back(i); //index into this chunk's evaluated list//
      }
      const size_t ns = sids.size();
      if(ns > 0)
      {
        std::vector<size_t> sg(ns); for(size_t i = 0; i < ns; i++) sg[i] = ids[sids[i]];
        cudaMemcpy(d_sids, sg.data(), ns * sizeof(size_t), cudaMemcpyHostToDevice);
        WidomScan_TrialFourier<<<ns, Nthread, 2 * Nthread * sizeof(double) + WIDOMSCAN_MAXSITES * sizeof(double3)>>>(Sims.Box, Sims.Box.FrameworkEik, P, d_sids, ns, kpoints, d_cross, d_self);
        checkCUDAErrorVDW("error in WidomScan_TrialFourier kernel"); cudaDeviceSynchronize(); checkCUDAErrorVDW("error in WidomScan_TrialFourier kernel (after sync)");
        cudaMemcpy(h_cross.data(), d_cross, ns * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(h_self.data(),  d_self,  ns * sizeof(double), cudaMemcpyDeviceToHost);
        nFourierEvaluated += ns;
      }
      //pass 2 (minE exactness, pre-filter on only): per voxel, take the exact minimum over the pass-1 trials; every pre-filtered//
      //trial whose rigorous lower bound lies BELOW it could still be the voxel minimum and gets its Fourier pass now. Any other //
      //pre-filtered trial has E_t >= lb >= that minimum, so afterwards minE is EXACTLY the minimum over all non-wall trials -- //
      //the same value a theta-off run computes. (A voxel with no pass-1 trial evaluates all of its pre-filtered trials.)       //
      sids2.clear();
      if(prefilterOn)
      {
        for(size_t g = g0; g < g1; g += X)
        {
          const size_t v = g / X;
          if(method == SCAN && wallVoxel[v]) continue;
          double best = 1.0e30;
          for(size_t t = 0; t < X; t++)
          {
            const size_t li = g + t - g0;
            if(t_state[li] != 2 || t_pref[li] != 0) continue;
            double a, b, c; const double Et = composeEt(t_slot[li], v, h_cross[t_fslot[li]], h_self[t_fslot[li]], a, b, c);
            if(Et < best) best = Et;
          }
          for(size_t t = 0; t < X; t++)
          {
            const size_t li = g + t - g0;
            if(t_state[li] != 2 || t_pref[li] != 1 || !(t_lb[li] < best)) continue;
            t_pref[li] = 2; t_fslot[li] = sids2.size(); sids2.push_back(t_slot[li]);
          }
        }
        const size_t ns2 = sids2.size();
        if(ns2 > 0)
        {
          std::vector<size_t> sg(ns2); for(size_t i = 0; i < ns2; i++) sg[i] = ids[sids2[i]];
          cudaMemcpy(d_sids, sg.data(), ns2 * sizeof(size_t), cudaMemcpyHostToDevice);
          WidomScan_TrialFourier<<<ns2, Nthread, 2 * Nthread * sizeof(double) + WIDOMSCAN_MAXSITES * sizeof(double3)>>>(Sims.Box, Sims.Box.FrameworkEik, P, d_sids, ns2, kpoints, d_cross, d_self);
          checkCUDAErrorVDW("error in WidomScan_TrialFourier kernel (minE pass)"); cudaDeviceSynchronize(); checkCUDAErrorVDW("error in WidomScan_TrialFourier kernel (minE pass) (after sync)");
          cudaMemcpy(h_cross2.data(), d_cross, ns2 * sizeof(double), cudaMemcpyDeviceToHost);
          cudaMemcpy(h_self2.data(),  d_self,  ns2 * sizeof(double), cudaMemcpyDeviceToHost);
          nFourierEvaluated += ns2; nPass2 += ns2;
        }
      }
      //ordered accumulation: voxel by voxel, trial by trial//
      for(size_t g = g0; g < g1; g += X)
      {
        const size_t v = g / X;
        SystemComponents.WidomGridTotalSamples[comp] += X;
        if(method == SCAN && wallVoxel[v])
        {
          SystemComponents.WidomGridFailedSamples[comp] += X; wallCount[v] = X;
          continue;
        }
        size_t nonWall = 0;
        for(size_t t = 0; t < X; t++)
        {
          const size_t gg = g + t; const size_t li = gg - g0;
          if(t_state[li] == 1) { SystemComponents.WidomGridFailedSamples[comp]++; wallCount[v]++; continue; }
          const size_t i = t_slot[li];
          nonWall++;
          if(t_pref[li] == 1)
          {
            //Fourier never run: E_t >= lb >= theta rigorously => censored, W = 0, in the denominator. No energy exists for it, so//
            //it is not in minE (a fully evaluated trial of this voxel is <= lb), not in the raw dump, and not in the global sums //
            //(the omitted true W is <= exp(-beta*theta), ~5e-8 at 5000 K / 298 K).                                              //
            SystemComponents.WidomGridAboveThreshold[comp]++; censCount[v]++;
            continue;
          }
          double cross = 0.0, self = 0.0;
          if(DoFourier)
          {
            const size_t f = t_fslot[li];
            if(t_pref[li] == 0) { cross = h_cross[f];  self = h_self[f];  }
            else                { cross = h_cross2[f]; self = h_self2[f]; }
          }
          double Evdw, Ereal, Eewald;
          const double Et = composeEt(i, v, cross, self, Evdw, Ereal, Eewald);
          const double W  = std::exp(-Beta * Et);
          //global accumulators: every fully evaluated attempt, UNTHRESHOLDED W//
          SystemComponents.WidomGridGlobalSumW[comp]  += W;
          SystemComponents.WidomGridGlobalSumEW[comp] += Et * W;
          if(Et < SystemComponents.WidomGridMinE[comp][v]) SystemComponents.WidomGridMinE[comp][v] = Et; //exact min over all non-wall trials (pass 2 guarantees it)//
          if(thetaOn && Et >= theta)
          {
            SystemComponents.WidomGridAboveThreshold[comp]++; censCount[v]++;
          }
          else
          {
            SystemComponents.WidomGridSumW[comp][v]      += W;
            SystemComponents.WidomGridSumEW[comp][v]     += Et * W;
            SystemComponents.WidomGridSumEwaldW[comp][v] += Eewald * W;
            wbuf.push_back(W); //error map: EXACTLY the SumW membership (walls/censored are absent = W=0, and stay in count=X)//
          }
          if(raw != nullptr)
            fprintf(raw, "%g %g %g %g %g %g %g %g %g\n", h_anc[i].x, h_anc[i].y, h_anc[i].z, W, Et * K, Evdw * K, Ereal * K, Eewald * K, TailConst * K);
        }
        if(nonWall > 0) SystemComponents.WidomGridCounts[comp][v] += X; //count = X on >= 1 non-wall trial; count = 0 reserved for true walls//
        //error map second moment, scaled by this voxel's largest kept W (fixed trial order; the max is order-free). Raw W^2 would   //
        //flush to zero below W ~ 1e-154 (betaF > 354) and report SE = 0 on the least-determined voxels; sum_t (W_t/Wmax)^2 cannot.   //
        if(!wbuf.empty())
        {
          double Wmax = 0.0;
          for(size_t t = 0; t < wbuf.size(); t++) if(wbuf[t] > Wmax) Wmax = wbuf[t];
          if(Wmax > 0.0)
          {
            double s = 0.0;
            for(size_t t = 0; t < wbuf.size(); t++) { const double w = wbuf[t] / Wmax; s += w * w; }
            SystemComponents.WidomGridSumW2Scaled[comp][v] = s;
            SystemComponents.WidomGridMaxW[comp][v]        = Wmax;
          }
          wbuf.clear();
        }
      }
    }
    const double tBend = omp_get_wtime();
    const size_t nPrefilterSkips = nPrefiltered - nPass2; //flagged by the pre-filter and never Fourier-evaluated//
    fprintf(OUT, "WidomScanGrid: Stage B: %zu trials evaluated (VDW+real), %zu Fourier evaluations (%zu of them in the minE pass), %zu trials flagged by the rigorous Fourier pre-filter of which %zu were censored without a Fourier pass, took %.5f secs\n",
            nTrialsEvaluated, nFourierEvaluated, nPass2, nPrefiltered, nPrefilterSkips, tBend - tB);

    //--- Censuses ---//
    size_t nWallTrials = SystemComponents.WidomGridFailedSamples[comp];
    size_t nCensTrials = SystemComponents.WidomGridAboveThreshold[comp];
    size_t nWallVoxels = 0, nAllCensVoxels = 0, nSupportVoxels = 0, nAdsVoxels = 0;
    for(size_t v = 0; v < Nvox; v++)
    {
      const size_t cnt  = SystemComponents.WidomGridCounts[comp][v];
      const double sumW = SystemComponents.WidomGridSumW[comp][v];
      if(cnt == 0) nWallVoxels++;
      else if(sumW <= 0.0) nAllCensVoxels++;
      else
      {
        nSupportVoxels++;
        //adsorption-possible: defined (count > 0, meanW > 0 as the writer tests it) AND E_W <= 0 K = the certificate's default 'eads:0' support//
        if(sumW / (double)cnt > 0.0 && SystemComponents.WidomGridSumEW[comp][v] / sumW * K <= 0.0) nAdsVoxels++;
      }
    }
    const double wall_end = omp_get_wtime();
    fprintf(OUT, "WidomScanGrid: component %d (%s): %zu voxels: %zu wall (count=0), %zu with count=X but sum(W)=0 (every non-wall trial censored or W underflowed -> betaF=50), %zu with support; %zu wall trials, %zu above-threshold trials of %zu; took %.5f secs\n",
            comp, mname.c_str(), Nvox, nWallVoxels, nAllCensVoxels, nSupportVoxels, nWallTrials, nCensTrials, NT, wall_end - tstart);

    //--- Sidecar: the reproducibility record (name contains no ".grid": certificate-reader rule) ---//
    {
      std::string sname = dirname + "ScanInfo_" + std::to_string(comp) + "_" + mname + ".txt";
      FILE* fs = fopen((cwd / sname).c_str(), "w");
      if(fs != nullptr)
      {
        fprintf(fs, "generator = %s (one-shot, NOT MC-sampled)\n", mname_method);
        fprintf(fs, "method = %s\nX = %zu\nscheme = %s\nseed = %llu (%s)\n", mname_method, X, (scheme == FIBONACCI) ? "fibonacci" : "random", seed, SystemComponents.WidomEnergyGridSeedSet ? "user-set" : "derived from RandomSeed via splitmix64");
        //label text identical to the .grid header (write_data.h): physics-complete | filtered-observable | unfiltered//
        if(thetaOn) fprintf(fs, "thresholdK = %.10g (internal %.10g); label = %s\n", theta * K, theta, (theta * K >= 5000.0) ? "physics-complete" : "filtered-observable");
        else        fprintf(fs, "thresholdK = off; label = unfiltered\n");
        fprintf(fs, "component = %d (%s), sites = %zu, anchor = site 0 (%s), linear = %s\n", comp, mname.c_str(), M, (type[0] < SystemComponents.PseudoAtoms.Name.size()) ? SystemComponents.PseudoAtoms.Name[type[0]].c_str() : "?", linear ? "yes" : "no");
        for(size_t a = 0; a < M; a++) fprintf(fs, "site %zu: type %zu (%s) q = %.10g vec = %.10g %.10g %.10g\n", a, type[a], (type[a] < SystemComponents.PseudoAtoms.Name.size()) ? SystemComponents.PseudoAtoms.Name[type[a]].c_str() : "?", q[a], sitevec[a].x, sitevec[a].y, sitevec[a].z);
        fprintf(fs, "dims = %d %d %d (%zu voxels), cell rows = [%.10g %.10g %.10g] [%.10g %.10g %.10g] [%.10g %.10g %.10g]\n", nx, ny, nz, Nvox, C[0], C[1], C[2], C[3], C[4], C[5], C[6], C[7], C[8]);
        fprintf(fs, "kvectors = %zu (kmax %d %d %d), alpha = %.10g, Ewald = %s, temperature = %.10g K, beta(internal) = %.10g\n", kpoints, Sims.Box.kmax.x, Sims.Box.kmax.y, Sims.Box.kmax.z, Sims.Box.Alpha, DoFourier ? "on" : "off", SystemComponents.Temperature, Beta);
        fprintf(fs, "constants: ExclusionIntra+ExclusionAtom = %.10g K, Tail = %.10g K, OverlapCriteria = %.10g K\n", ExclConst * K, TailConst * K, FF.OverlapCriteria * K);
        fprintf(fs, "self-calibration: %s, reference voxel %zu, residual (kernel - MC path) = %.6f K %s\n", CalibDone ? "done" : "skipped", refVoxel, CalibResidual * K, (CalibDone && std::fabs(CalibResidual * K) > 5.0) ? "HARD WARNING (> 5 K)" : "");
        if(method == SCAN)
          fprintf(fs, "pre-check: hard-core rule (a) minR < 0.9 A (point-level skip, always on); no energy-based point-level rule\npoint-level: %zu wall voxels (%zu by hard-core rule alone)\n", nWallVox, nHardCoreVox);
        if(prefilterOn) fprintf(fs, "Fourier pre-filter: rigorous bound, PhiBound = %.6f K/e, sum|q| over Fourier-cross sites = %.10g e, margin = %.6f K (trial censored without Fourier iff E_vdw+E_real%s - Excl + Tail - margin >= theta); minE pass re-evaluates every pre-filtered trial whose bound lies below the voxel's exact minimum\n",
                                    PhiBound * K, Qcross, PrefilterMargin * K, (method == SCAN) ? "+anchor recip" : "");
        else            fprintf(fs, "Fourier pre-filter: not applicable (%s)\n", thetaOn ? "Ewald off" : "threshold off");
        fprintf(fs, "trials: total %zu, evaluated %zu, wall %zu, above-threshold %zu, Fourier evaluations %zu (minE pass %zu), Fourier pre-filter skips %zu\n", NT, nTrialsEvaluated, nWallTrials, nCensTrials, nFourierEvaluated, nPass2, nPrefilterSkips);
        fprintf(fs, "voxels: wall (count=0) %zu, all-censored (count=X, W=0) %zu, with support (count>0 and meanW>0 = the certificate's 'all' support) %zu, adsorption-possible (E_W<=0 K among those = the certificate's default 'eads:0' support) %zu\n", nWallVoxels, nAllCensVoxels, nSupportVoxels, nAdsVoxels);
        fprintf(fs, "global <W> (unthresholded W over every Fourier-evaluated trial, all %zu attempts in the denominator; each pre-filter-skipped trial omits a W <= exp(-beta*theta)) = %.10g; global sum(E*W)/sum(W) = %.5f K\n", NT,
                SystemComponents.WidomGridGlobalSumW[comp] / (double)NT, (SystemComponents.WidomGridGlobalSumW[comp] > 0.0) ? SystemComponents.WidomGridGlobalSumEW[comp] / SystemComponents.WidomGridGlobalSumW[comp] * K : 0.0);
        //Error-map summary: Boltzmann-weighted RMS of the per-voxel betaF standard error (Kelvin, WidomGrid_BetaFSE_K) over    //
        //the certificate's support, defined exactly as widom_certificate.py's support_mask() does with both members = this   //
        //one. A voxel is DEFINED iff count > 0 AND sum(W) > 0 (the writer prints the placeholders E_W = 0.0 / betaF = 50 for //
        //an all-censored or underflowed voxel with count = X, sum(W) = 0 -- those are NOT data and are unsupported here and  //
        //in the certificate alike). Three support rules, three lines:                                                        //
        //  se_rms_support_K    rule 'all' (selectable): EVERY defined voxel. Walls are removed                               //
        //                      by construction (count = 0) and theta censors the repulsive shell, so every defined voxel    //
        //                      (>= 1 sub-theta trial) is physically meaningful and the Boltzmann weight below already       //
        //                      concentrates the number on the deep wells; no quantile cut.                                  //
        //  se_rms_deepest20_K  rule 'deepest20' (LEGACY: the MC production-wave rule, kept for continuity with sidecars     //
        //                      written earlier and with MC-grid certificates): the lowest-E_W 20% of ALL voxels             //
        //                      with undefined voxels ranked last (stable order, ties by voxel index).                       //
        //  se_rms_eads0_K      rule 'eads:0' (the certificate's DEFAULT for scan/stratified,                               //
        //                      refining 'all'): the ENERGY-DEFINED "adsorption-possible" voxels = defined AND E_W <= 0 K.   //
        //                      E_ads = 0 K is a CERTIFICATION parameter (the certificate's --support eads:K), not a         //
        //                      generation parameter: theta still decides what this generator censors; the sidecar only     //
        //                      reports the default cutoff so it can be compared with the pair's dF_K under the same rule.   //
        //Weight exp(-clip(E_W,-6000,6000)/T) at this system's Temperature (run_widom_pair.py certifies at the same T).       //
        //Voxels whose SE is undefined (count < 2, X = 1) are dropped and counted. Each line is directly comparable to the   //
        //replicate-pair dF_K computed with the SAME rule (never across rules) -- the same weighted RMS of a betaF           //
        //difference: a pair of independent members has dF_K ~ sqrt(2) * this if the sample variance is faithful; a heavy   //
        //unsampled tail makes this an UNDER-estimate (the pair remains the gate).                                          //
        {
          const double Tk = SystemComponents.Temperature;
          std::vector<size_t> order; order.reserve(Nvox);
          std::vector<double> ewK(Nvox, 1.0e9); //undefined -> ranked last, like the certificate's nan_to_num(1e9)//
          for(size_t v = 0; v < Nvox; v++)
          {
            order.push_back(v);
            const size_t cnt  = SystemComponents.WidomGridCounts[comp][v];
            const double sumW = SystemComponents.WidomGridSumW[comp][v];
            const double mW   = (cnt > 0) ? sumW / (double)cnt : 0.0; //the writer's meanW (its betaF test is meanW > 0, FTZ host: sumW/count can flush)//
            if(cnt > 0 && mW > 0.0) ewK[v] = SystemComponents.WidomGridSumEW[comp][v] / sumW * K; //defined: count > 0 && meanW > 0 (= support_mask)//
          }
          //one accumulation routine for both rules: `num/den` over the given voxel list, dropping undefined-SE voxels//
          auto accumulate = [&](const std::vector<size_t>& vox, size_t nTake, double& num, double& den, size_t& nUsed, size_t& nUndef)
          {
            num = 0.0; den = 0.0; nUsed = 0; nUndef = 0;
            for(size_t r = 0; r < nTake && r < vox.size(); r++)
            {
              const size_t v = vox[r];
              if(!(SystemComponents.WidomGridCounts[comp][v] > 0) || !(ewK[v] < 1.0e9)) continue; //not defined -> not support//
              const double se = WidomGrid_BetaFSE_K(SystemComponents, comp, v, -1.0);
              if(se < 0.0) { nUndef++; continue; }
              const double w = std::exp(-std::min(6000.0, std::max(-6000.0, ewK[v])) / Tk);
              num += w * se * se; den += w; nUsed++;
            }
          };
          double num = 0.0, den = 0.0; size_t nUsed = 0, nUndef = 0;
          //rule 'all': every defined voxel, in voxel order (order[] is still the identity here)//
          accumulate(order, Nvox, num, den, nUsed, nUndef);
          if(den > 0.0) fprintf(fs, "se_rms_support_K = %.6g (rule: all; Boltzmann-weighted RMS of the per-voxel betaF standard error, Kelvin, over ALL non-wall voxels = every voxel with count > 0 and meanW > 0, the certificate's default support for scan/stratified grids: %zu voxels used, %zu with undefined SE; compare with the replicate-pair dF_K under the same rule, expected dF_K ~ sqrt(2) x this when the sample variance is faithful; an unsampled heavy tail makes it an UNDER-estimate)\n", std::sqrt(num / den), nUsed, nUndef);
          else          fprintf(fs, "se_rms_support_K = nan (rule: all; no non-wall voxel with a defined standard error: %zu support voxels had count < 2)\n", nUndef);
          //rule 'deepest20' (legacy): lowest-E_W 20% of ALL voxels, undefined ranked last, fixed order (ties by voxel index)//
          std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b){ return ewK[a] < ewK[b]; });
          const size_t nSup = (size_t)(0.20 * (double)Nvox);
          accumulate(order, nSup, num, den, nUsed, nUndef);
          if(den > 0.0) fprintf(fs, "se_rms_deepest20_K = %.6g (rule: deepest20, LEGACY for continuity with pre-2026-09-24 sidecars and with MC-grid certificates; same RMS over the lowest-E_W 20%% of all voxels, undefined ranked last: %zu voxels used, %zu with undefined SE)\n", std::sqrt(num / den), nUsed, nUndef);
          else          fprintf(fs, "se_rms_deepest20_K = nan (rule: deepest20; no support voxel with a defined standard error: %zu support voxels had count < 2)\n", nUndef);
          //rule 'eads:0' (the certificate's default): the defined voxels with E_W <= 0 K, in voxel order (identity order, independent of the sort above)//
          std::vector<size_t> ads; ads.reserve(nAdsVoxels);
          for(size_t v = 0; v < Nvox; v++) if(ewK[v] <= 0.0) ads.push_back(v); //ewK is 1e9 on undefined voxels, so this is "defined AND E_W <= 0"//
          accumulate(ads, ads.size(), num, den, nUsed, nUndef);
          if(den > 0.0) fprintf(fs, "se_rms_eads0_K = %.6g (rule: eads:0; the certificate's DEFAULT support for scan/stratified grids since 2026-09-24: same RMS over the adsorption-possible voxels = count > 0, meanW > 0 and E_W <= 0 K (E_ads = 0 K is a certification parameter, not a generation parameter; theta governs generation): %zu voxels used, %zu with undefined SE; compare with the replicate-pair dF_K under the same rule)\n", std::sqrt(num / den), nUsed, nUndef);
          else          fprintf(fs, "se_rms_eads0_K = nan (rule: eads:0; no adsorption-possible voxel with a defined standard error: %zu such voxels had count < 2)\n", nUndef);
        }
        fprintf(fs, "wall time = %.5f s (Stage A %.5f s, Stage B %.5f s)\n", wall_end - tstart, tB - tstart, tBend - tB);
        fprintf(fs, "wall policy: drop-never-cap; wall trials binned as W=0 in the denominator; count=0 means wall/fully-excluded voxel; censored trials keep count=X\n");
        fclose(fs);
      }
    }
    //--- Optional _WallFraction.cube: fraction of the X trials that hit a wall, per voxel ---//
    {
      std::vector<double> wf(Nvox);
      for(size_t v = 0; v < Nvox; v++) wf[v] = (double)wallCount[v] / (double)X;
      std::string base = dirname + "WidomEnergyGrid_" + std::to_string(comp) + "_" + mname + "_WallFraction";
      WidomScan_WriteCube((cwd / (base + ".cube")).string(),
                          "gRASPA Widom insertion-energy grid (" + std::string(mname_method) + " generator), component " + std::to_string(comp) + " (" + mname + ")",
                          "fraction of the " + std::to_string(X) + " trials per voxel flagged as wall (overlap); censored trials are NOT walls",
                          C, nx, ny, nz, wf);
    }

    cudaFree(d_ids); cudaFree(d_sids); cudaFree(d_vdw); cudaFree(d_real); cudaFree(d_flag); cudaFree(d_anc); cudaFree(d_cross); cudaFree(d_self);
    cudaFree(P.sitevec); cudaFree(P.proj); cudaFree(P.q); cudaFree(P.type); cudaFree(P.fib);
  }

  //--- The UNCHANGED writer, fed the same accumulators; then block the MC phase-end write ---//
  WriteWidomEnergyGrid(SystemComponents, HostBox, systemId);
  SystemComponents.WidomGridWritten = true;
  fprintf(OUT, "=============== END OF ONE-SHOT WIDOM ENERGY GRID (%s), total %.5f secs ===============\n\n", mname_method, omp_get_wtime() - tstart_all);
}
