document.addEventListener("DOMContentLoaded", function () {
    fetch("sidebar.html")
        .then(response => {
	    if (!response.ok) {
		throw new Error("Failed to load sidebar.html");
	    }
	    return response.text();
	})
        .then(html => {
	    document.getElementById("sidebar-container").innerHTML = html;
	})
        .catch(error => console.error(error));
});
