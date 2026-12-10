import torch
from torch import nn

class MultiTaskMLP(nn.Module):
    def __init__(self, n_features, n_tasks=5):
        super().__init__()
        self.encoder = nn.Sequential(nn.LayerNorm(n_features), nn.Linear(n_features,256),
            nn.GELU(), nn.Dropout(0.1), nn.Linear(256,128), nn.BatchNorm1d(128))
        self.heads = nn.ModuleList([nn.Sequential(nn.GELU(),nn.Dropout(0.1),
            nn.LayerNorm(128),nn.Linear(128,1)) for _ in range(n_tasks)])

    def forward(self,x):
        z=self.encoder(x)
        return torch.sigmoid(torch.cat([head(z) for head in self.heads],dim=1))

class AutomaticWeightedLoss(nn.Module):
    def __init__(self,n_tasks):
        super().__init__()
        self.params=nn.Parameter(torch.ones(n_tasks))

    def forward(self,losses):
        variance=self.params.square().clamp_min(1e-8)
        return (0.5*losses/variance+torch.log1p(variance)).sum()
