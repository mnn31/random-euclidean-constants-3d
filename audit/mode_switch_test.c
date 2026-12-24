/* Mode-switch test: the same division under FE_DOWNWARD and then FE_UPWARD, inside an OpenMP parallel region and
   serially. Correct code prints two different results (0x1.5555555555555p-2 and 0x1.5555555555556p-2). */
#include <stdio.h>
#include <fenv.h>
int main(void){
  #pragma omp parallel num_threads(2)
  { volatile double one = 1.0, three = 3.0; double d, u;
    fesetround(FE_DOWNWARD); d = one / three;
    fesetround(FE_UPWARD); u = one / three;
    #pragma omp critical
    printf("parallel: down %a up %a\n", d, u); }
  { volatile double one = 1.0, three = 3.0; double d, u;
    fesetround(FE_DOWNWARD); d = one / three;
    fesetround(FE_UPWARD); u = one / three;
    printf("serial:   down %a up %a\n", d, u); }
  return 0; }
