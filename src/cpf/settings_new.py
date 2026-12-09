from pathlib import Path
from typing import Literal


class Calibration:
    """
    We might need to have one for each workflow type eventually
    """

    def __init__(
        self,
    ):
        self.type: Literal["Dioptas", ""] = ""
        self.data: Path | dict | None = None
        self.mask: Path | dict | None = None
        self.parameters: Path | dict | None = None
        self.detector: Literal[
            "Pilatus1M",
            "",
        ] = ""
        self.pixel_size: float | None = None  # Can possibly phased out in future


class DataFile:
    def __init__(self):
        self.basename: str = None
        self.directory = Path(".")
        self.file_list: list[str | Path] = []
        self.file_number: int = 0
        self.image_list: list[str | Path] = []
        self.image_number: int = 0


class BaseSettings:
    """
    All the shared functions
    """

    def __init__(self):
        pass


class XRDSettings(BaseSettings):
    """
    Inherits shared functions, and you can set defaults for this class here

    In here, you'd have workflow-specific functions that package the incoming
    data in a way that the shared functions can then handle
    """

    def __init__(self):
        super.__init__()  # Load the parent class
        # Set the default values associated with this workflow


class CascadeSettings(BaseSettings):
    """
    Inherits shared functions, and you can set defaults for this class here
    """


class RadioSettings(BaseSettings):
    """
    Inherits shared functions, and you can set defaults for this class here
    """
