"""Warning category for deprecated mdinterface options."""


class MDInterfaceDeprecationWarning(FutureWarning):
    """Warning emitted when a deprecated mdinterface option is used.

    Subclasses :class:`FutureWarning` rather than :class:`DeprecationWarning`
    so that Python shows it to package users by default.
    """
