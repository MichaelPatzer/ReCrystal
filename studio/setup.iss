#define Runtime GetEnv("pythonLocation")
[Setup]
AppId=ReCrystalStudio
AppName=ReCrystal Studio
AppVersion=0.3.0
DefaultDirName={localappdata}\Programs\ReCrystalStudio
PrivilegesRequired=lowest
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
OutputDir=dist
OutputBaseFilename=ReCrystal-Studio-Setup-x64
Compression=lzma/fast
SolidCompression=yes
WizardStyle=modern
UninstallDisplayIcon={app}\runtime\pythonw.exe
[Files]
Source: "{#Runtime}\*.dll"; DestDir: "{app}\runtime"
Source: "{#Runtime}\python*.exe"; DestDir: "{app}\runtime"
Source: "{#Runtime}\LICENSE.txt"; DestDir: "{app}\runtime"
Source: "{#Runtime}\DLLs\*"; DestDir: "{app}\runtime\DLLs"; Flags: recursesubdirs
Source: "{#Runtime}\tcl\*"; DestDir: "{app}\runtime\tcl"; Flags: recursesubdirs
Source: "{#Runtime}\Lib\*"; DestDir: "{app}\runtime\Lib"; Excludes: "__pycache__,*.pyc,\site-packages,\test,\idlelib,\ensurepip"; Flags: recursesubdirs
Source: "vendor\*"; DestDir: "{app}\runtime\Lib\site-packages"; Excludes: "__pycache__,*.pyc"; Flags: recursesubdirs
Source: "*.py"; DestDir: "{app}"
Source: "demo.*"; DestDir: "{app}"
Source: "..\README.md"; DestDir: "{app}"
Source: "..\docs\guide.md"; DestDir: "{app}\docs"
Source: "..\LICENSE"; DestDir: "{app}"
[Icons]
Name: "{autoprograms}\ReCrystal Studio"; Filename: "{app}\runtime\pythonw.exe"; Parameters: "-EsB ""{app}\desktop.py"""; WorkingDir: "{app}"
Name: "{autodesktop}\ReCrystal Studio"; Filename: "{app}\runtime\pythonw.exe"; Parameters: "-EsB ""{app}\desktop.py"""; WorkingDir: "{app}"
[Run]
Filename: "{app}\runtime\pythonw.exe"; Parameters: "-EsB ""{app}\desktop.py"""; WorkingDir: "{app}"; Description: "Open ReCrystal Studio"; Flags: postinstall nowait skipifsilent
