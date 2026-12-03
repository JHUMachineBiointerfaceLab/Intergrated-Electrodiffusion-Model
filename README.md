# CI

## Running Locally

### Install Nektos/Act

https://nektosact.com/installation/index.html

https://learn.microsoft.com/en-us/powershell/scripting/install/install-powershell-on-windows?view=powershell-7.5#winget

```powershell
winget install nektos.act
winget install --id Microsoft.PowerShell --source winget
```

### Running

On Windows: (Validated on Developer Powershell for VS 18)
```PS
act push `
  --job build `
  --matrix 'runner:windows-2022' `
  --artifact-server-path ./.artifacts `
  -P windows-2022=-self-hosted
```

On Ubuntu or WSL
```bash
act push \
  --matrix 'runner:ubuntu-22.04' \
  --artifact-server-path ./.artifacts \
  --platform 'ubuntu-22.04=ghcr.io/catthehacker/ubuntu:pwsh-22.04'
```

On macOS? Submit a pull request!

