!> Simulation hooks for AMR Tester
!> Uses param module for test selection via input file or command line
module simulation
   use param, only: param_init, param_final, param_read, param_exists
   use messager, only: log, die
   implicit none

contains

   !> Initialization hook
   subroutine simulation_init()
      call log("Simulation Init: AMR Tester")
      call param_init()
   end subroutine simulation_init

   !> Run selected test(s)
   subroutine simulation_run()
      use mod_louver, only: louver_simulation

      call log("Simulation Run: AMR Louver")
      call louver_simulation() 
   end subroutine simulation_run

   !> Finalization hook
   subroutine simulation_final()
      call log("Simulation Final: Done")
      call param_final()
   end subroutine simulation_final

end module simulation
