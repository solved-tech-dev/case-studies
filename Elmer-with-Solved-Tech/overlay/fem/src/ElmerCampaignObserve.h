#ifndef ELMER_CAMPAIGN_OBSERVE_H
#define ELMER_CAMPAIGN_OBSERVE_H
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
void ElmerCampaignBackend(const char *);
void ElmerCampaignStatus(int,int,int);
void ElmerCampaignLibraryResidual(double,double,double);
void ElmerCampaignReuse(int,int,int);
void ElmerCampaignPhase(int,int);
void ElmerCampaignError(const char *);
void ElmerCampaignLinearFailure(void);
void ElmerCampaignScaledFailureResult(const double *);
void ElmerCampaignBackendX0(int,const double *);
void ElmerCampaignBackendZeroX0(int);
void ElmerCampaignDeferStatistics(void(*)(void*),void *);
#ifdef __cplusplus
}
#endif
#endif
